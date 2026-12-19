# How much angular momentum does the rotation noise measure?

## Result for PC-7672

With one fixed positive kick $q$ per event, the coefficient of the **self-pair** in the torque covariance, divided by the mean torque, is exactly $q$. Subtracting the gas and dividing out the mechanical response at zero frequency retains the correlations between different events as well. This gives

```math
\boxed{q_{\rm dc}=q F,\qquad
F=\lim_{T\to\infty}\frac{\mathrm{Var}N_T}{\mathbb E N_T}.}
```

Here $N_T$ counts the intrinsic relaxation events in a time interval of length $T$ at fixed operating speed. The count Fano factor $F$ is one for Poisson counts. For known $`F>0`$ the shot contribution can be recovered by dividing $q_{\rm dc}$ by $F$. Even a lone $S_-$ channel can have $F\ne1$.

The main result below is an exact identity and an exponential bound for $F-1$ **without assuming Poisson statistics**. They apply to the resonantly driven, collectively damped spin in the proposed experiment, with the linear, additive mechanics of the cited theory. We prove exponential suppression at any fixed drive ratio below the collective spin threshold. The *mechanical* stability threshold can still be very close.

For example, with the field and damping ratios in the cited theory, varying drag at exact resonance gives a fold near half the drive angular frequency. For all $2S\ge32$ in the specified neighborhood of that fold, on its stable side, the following are upper bounds on the fractional error in inferring $q$ due solely to correlations between distinct events.

| Measurement after response and gas calibration | Bound |
|---|---:|
| Zero-frequency limit | $2\times10^{-45}$ |
| Integrated torque, any rectangular time window | $10^{-19}$ |
| Spectrum at any frequency where the measurement model holds | $3\times10^{-12}$ |

These are theoretical bounds on one systematic effect. They give no such accuracy guarantee for an instrument. Under exclusive transfer of the angular momentum lost in one lowering to the axial rotor, $q=\hbar$. The model then predicts $q_{\rm dc}/\hbar$ extremely close to one in this regime. At each finite spin exact equality can hold at only finitely many speeds on the resonant scan. Neither the exclusivity of transfer in a real particle nor an experimental value of $q$ is established here.

## 1. From rotation to torque

Take the positive axis along the mean kick. Write $`v>0`$ for the steady angular velocity, $I$ for the moment of inertia and $-\beta v$ for the gas drag with $`\beta>0`$. Assume all other mean torques have been removed. On a single branch the proposed scalar linearization is

```math
\bar\tau(v)=\beta v,\qquad
I\dot x+\epsilon x=\xi_g+\xi_s,\qquad
x=\Omega_z-v,\qquad \epsilon=\beta-\bar\tau'(v)>0.
```

The derivative is at fixed fields and drive. The intrinsic spin noise $\xi_s$ is evaluated at $v$. The response of the mean spin torque to $x$ has already been included in $\epsilon$. Counting feedback a second time in the intrinsic noise would change the inference.

Use connected two-sided spectra $`P_x(\nu)=\int_{\mathbb R}e^{-i\nu t}\mathrm{Cov}(x(t),x(0))\,dt`$, with angular frequency $\nu$ and inverse measure $d\nu/(2\pi)$. For uncorrelated inputs and additive uncorrelated readout noise, the calibrated quantity is

```math
\boxed{
Q(\nu)=\frac{[P_{\rm meas}(\nu)-P_{\rm read}(\nu)]/|\chi(\nu)|^2-G(\nu)}
{\beta v},\qquad
|\chi(\nu)|^{-2}=\epsilon^2+I^2\nu^2 .
} \tag{1}
```

This follows by Fourier transforming the linear equation. $G$ is gas **torque** noise, $`2\beta k_BT_g`$ for the assumed equilibrium white gas bath at temperature $T_g$. One can determine $\beta$ from free decay, $G$ from a matched reference converted to torque with its own susceptibility, and the driven $\chi$ by injecting a small known axial torque. Calibrate backgrounds at the same gas conditions and check speed dependence. In a more general linear system use the measured transfer function common to these torques. Correlated inputs require cross terms. Convert doubled spectra to this convention before using (1).

In particular, with white input, the rotation power at zero grows as $\epsilon^{-2}$ while its half-width falls to $\epsilon/I$. Gas and spin noise share this gain. Their self-pair to gas ratio is $`qv/(2k_BT_g)`$. Use records long compared with $I/\epsilon$ for a direct plateau measurement and short compared with branch switching, with fluctuations small enough for linear response. At $\epsilon=0$ the white-noise linear model has no stationary rotation-rate variance. A spectrum containing switches between branches needs separate modeling.

For simple stationary counts of intensity $\lambda$, write $\xi_s=q(\dot N-\lambda)$, so $\bar\tau=q\lambda$. In the covariance of the point train, each event paired with itself gives $\lambda\delta(t)$. Write $c(t)$ for the connected distinct-event density, assumed integrable. Integrating the covariance over a square of side $T$ gives

```math
Q(\nu)=q\left(1+\lambda^{-1}\int_{\mathbb R} e^{-i\nu t}c(t)\,dt\right),\qquad
\frac{\mathrm{Var}N_T}{\lambda T}
=1+\frac{2}{\lambda}\int_0^T(1-t/T)c(t)\,dt . \tag{2}
```

Thus $Q(0)=qF$ by dominated convergence. The shot term alone gives $q^2\lambda/\bar\tau=q$. To measure the finite-window version, form the impulse
$`U_T=I[x(T)-x(0)]+\epsilon\int_0^T x(t)\,dt`$.
After correcting the readout, $`(\mathrm{Var}U_T/T-G)/\bar\tau=q\mathrm{Var}N_T/(\lambda T)`$ for white gas. This exact endpoint correction avoids a long-window approximation to the mechanical filter.

The spin transfer assumption has a precise meaning. With dimensionless spin operators, $`[\hbar S_z,S_-]=-\hbar S_-`$. For an internal joint jump $S_-\otimes R$ conserving $`\hbar S_z+L_z`$ of spin and rotor, $[L_z,R]=\hbar R$. This shifts rotor angular momentum by $+\hbar$ even for an initial spin superposition. A spin-only master equation cannot establish this joint jump. For example, if independent Poisson events give random impulses $J$, the same self-pair calculation gives $\mathbb E[J^2]/\mathbb E[J]$. A fraction of events delivering zero and the rest delivering $\hbar$ give the same ratio $\hbar$ for any nonzero success fraction. Likewise, independent opposite kicks of magnitude $\hbar$ with rates $`\lambda_+>\lambda_-`$ give $`\hbar(\lambda_++\lambda_-)/(\lambda_+-\lambda_-)`$. A physical claim of single-channel dominance must control both the noise and the mean of other processes.

## 2. Resonant spin model and exact count identity

Use the spin master equation of [Sato, Oue, Matsuo and Kato, Phys. Rev. B 108, 094428 (2023)](https://doi.org/10.1103/PhysRevB.108.094428), citing equation numbers from [arXiv:2306.12193v2](https://arxiv.org/html/2306.12193v2). Take $g_{\rm SR}=1$, $\omega=\omega_0$, $`v<\omega`$, with their Eqs. (12), (13), (28). The spin detuning in the drive frame vanishes because both the drive and spin frequencies in the body frame shift by $-v$. Let

```math
n=2S\ge1,\quad d=n+1,\quad
\Gamma=\alpha(\omega-v)/S,\quad
a=\frac{|\mu_0\gamma|h}{\Gamma}=\frac{2\Omega}{\Gamma},\qquad
\eta=\frac aS .
```

Here $\Omega$ on the right is the paper's microwave coupling. Choose the transverse phase to make the drive commutator real. In time units $1/\Gamma$, with $`D[L]\sigma=L\sigma L^\dagger-\{L^\dagger L,\sigma\}/2`$, the generator and counted jump are

```math
\mathcal L\sigma=D[S_-]\sigma+\frac a2[S_+-S_-,\sigma]
=D[A]\sigma,\quad A=S_- - a\mathbf1,\qquad
\mathcal J\sigma=S_-\sigma S_+ . \tag{3}
```

The equality follows by expansion. **The counted operator stays $S_-$.** Counting the displaced $A$ changes the statistics. Assume the irreducible spin- $S$ sector, $`a>0`$, and no other channels. The identification of $\Gamma$ with Gilbert damping is a modeling input. We keep the resulting quantum dynamics exact at finite $S$.

For clarity, set $`H_{\rm eff}=a(S_+-S_-)/2-S_+S_-/2`$. The part $\mathcal L-\mathcal J$ propagates a state as $`e^{tH_{\rm eff}}\sigma e^{tH_{\rm eff}^\dagger}`$. Iterating variation of constants inserts $\mathcal J$ at all ordered event times. Each term preserves positivity, the sum preserves trace because $\mathrm{tr}\mathcal L\sigma=0$, and the traces of the individual integrands give the event densities. This gives both the count interpretation and the positivity used below.

Define

```math
P=A^\dagger A,\quad C=A^{-1},\quad Z=\mathrm{tr}(CC^\dagger),
\quad W=a^2 Z,\quad
\rho=CC^\dagger/Z,\quad p=d/Z,\quad \delta=d/W .
```

The inverse exists since $S_-$ is nilpotent. This stationary state is familiar from cooperative resonance fluorescence, for example [Song et al., supplement Eq. (S13)](https://arxiv.org/pdf/2408.11086v2). Indeed $A\rho A^\dagger=P\rho=\rho P=\mathbf1/Z$. For $`K=S_+S_-`$, the dimensionless count rate $r$ and the centered post-jump matrix $E$ satisfy

```math
r=\mathrm{tr}(K\rho)=a^2-p,\quad \lambda=\Gamma r,\qquad
E=\mathcal J\rho-r\rho
=\frac{\mathbf1+a(C+C^\dagger)+d\rho}{Z}. \tag{4}
```

Use $S_-=A+a\mathbf1$ and $\mathrm{tr}C=-d/a$.

Write $w_k=(k!)^2\binom{n+k+1}{2k+1}a^{-2k}$ for $0\le k\le n$. Then

```math
 W=\sum_k w_k,\qquad m=\frac{\sum_k k w_k}{W},\qquad
 z=\mathrm{tr}(\rho S_z)=-m/2 . \tag{5}
```

In the orthonormal basis indexed by $j=0,\ldots,n$, $S_z$ has entries $j-S$ and $S_-$ lowers $j$ with amplitude $\sqrt{j(d-j)}$. Expand $`-aC=\sum_{k=0}^n(S_-/a)^k`$. The squared entries of the $k$-th superdiagonal at row $i$ are
$(k!)^2\binom{i+k}k\binom{n-i}k a^{-2k}$.
Summing gives $w_k$ by counting subsets of size $2k+1$ of $n+k+1$ elements according to their middle element. Reflection $i\mapsto n-k-i$ gives mean row $(n-k)/2$, proving (5). In particular $`W>d`$.

**Theorem.** With $`\|\cdot\|_2`$ the Hilbert-Schmidt norm, take the centered Hermitian solution

```math
-\mathcal L^*Y=P-p\mathbf1,\qquad \mathrm{tr}(\rho Y)=0,\qquad
B=[A,Y]C,\quad b=\|B\|_2,\quad M=a+d/2 .
```

Here $`\mathcal L^*`$ acts on observables. Then

```math
\boxed{
 F-1=\frac{b^2-4dm}{W-d},\qquad
 d^2\mathrm{tr}(\rho^2)-d\le b^2\le 4d^2 M^2 .
} \tag{6}
```

Consequently, for $\eta\le1$,

```math
 |F-1|\le\frac{4d^4}{W-d}. \tag{7}
```

### Proof

For any observable $V$, expansion of the dissipator and stationarity give

```math
-2\mathrm{Re}\mathrm{tr}(\rho V^\dagger\mathcal L^* V)
=\mathrm{tr}(\rho[A,V]^\dagger[A,V])
=\|[A,V]C\|_2^2/Z. \tag{8}
```

In fact subtract $`(\mathcal L^*V^\dagger)V+V^\dagger\mathcal L^*V`$ from $`\mathcal L^*(V^\dagger V)`$ before taking the trace. The semigroup contracts the resulting $\rho$-weighted norm. An imaginary-axis eigenoperator and its adjoint must both commute with $A$ by (8). Such an operator commutes with $S_\pm$, hence with $S_z$, and is scalar by the connected ladder. Contractivity excludes Jordan growth at zero. Thus centered observables decay exponentially for each fixed spin, giving existence and uniqueness of $Y$ and convergence of the covariance integrals.

For positive dimensionless lag $t$, the connected count density is
$`\mathrm{tr}[(K-r\mathbf1)e^{t\mathcal L} E]`$.
Indeed the first jump prepares the unnormalized state $\mathcal J\rho$, evolution sums over all intervening jumps, and tracing $K$ against the resulting state supplies the second intensity. The self-pair is already included in (2). Direct expansion gives

```math
K-r\mathbf1=-2\mathcal L^* S_z-(P-p\mathbf1).
```

Thus $X=2S_z-Y$ solves $`-\mathcal L^*X=K-r\mathbf1`$. Integrating the lag derivative gives

```math
 F-1=\frac{2}{r}\mathrm{tr}(X E). \tag{9}
```

This identity uses ordinary jump correlations. Related displaced-intensity identities appear in [He and Duan, End Matter B](https://arxiv.org/pdf/2611.36437). Here the target is the bare lowering count below threshold.

Sandwich the equation for $Y$ between $C^\dagger$ and $C$ to find

```math
 (B+B^\dagger)/2=\mathbf1-p C^\dagger C .
```

Since $S_z$ changes sign upon reversing the ladder and reversal exchanges $C$ and $C^\dagger$, we have $\mathrm{Re}\mathrm{tr}(B S_z)=dz$. Also $B=AYC-Y$ and $[A,S_z]=A+a\mathbf1$, so cyclicity gives

```math
\mathrm{tr}(B S_z)=-\mathrm{tr}Y-a\mathrm{tr}(YC).
```

Equation (4) now yields
$Z\mathrm{tr}(Y E)=-\mathrm{tr}Y-2dz$ and
$Z\mathrm{tr}(S_z E)=dz$.
By (8), $b^2=2\mathrm{tr}Y$ since $\rho P=\mathbf1/Z$ and $Y$ is centered. Inserting in (9) proves the equality in (6). The squared norm of the Hermitian part of $B$ gives its lower bound.

For the upper bound we use an elementary spin inequality for Hermitian $V$ and $V_0=V-(\mathrm{tr}V/d)\mathbf1$,

```math
\|V_0\|_2\le \|[S_-,V]\|_2\le M\|[A,V]C\|_2. \tag{10}
```

For the first inequality average the equal squared commutator norms for $S_-$ and $S_+$. Split $V$ into diagonals $V_j$ of row minus column $j$. Within each commutator the images are orthogonal. For each $V_j$ the difference of the lowering and raising squared norms is $`2j\|V_j\|_2^2`$ by $`[S_+,S_-]=2S_z`$. Their average therefore controls every off-diagonal norm squared. For diagonal entries $t_i$ use

```math
\sum_i |t_i-\bar t|^2=d^{-1}\sum_{i<j}|t_i-t_j|^2
\le\sum_{k=1}^n k(d-k)|t_k-t_{k-1}|^2
```

by telescoping and Cauchy-Schwarz. The second inequality in (10) uses $`\|A\|_{\rm op}\le M`$. Consequently
$b^2=2\mathrm{tr}Y=-2d\mathrm{tr}(\rho Y_0)\le2d M b$.
This finishes (6), and (7) follows since $M\le d$ and $m\le n$.

### Size and sharpness of the correction

For example, $n=2$, $a=1/8$ gives $F=35970305939/36008628370$ by the linear equations above, checked independently below. More generally, at each fixed finite $n$ the weak-drive expansion is

```math
 F-1\sim-\frac{3dn}{(n!)^2}\,a^{2n}\qquad (a\downarrow0).
```

Indeed as $a\to0$, the top power in $-aC$ gives $\rho\to |0\rangle\langle0|$, $W\sim(n!)^2a^{-2n}$, $p\to0$ and $m\to n$. The centered equation for $Y$ stays nonsingular in the limit. To see this, at $a=0$ the generator maps $|i\rangle\langle j|$ to a multiple of $|i-1\rangle\langle j-1|$ (zero on the boundary) plus the original matrix unit times $`-[i(d-i)+j(d-j)]/2`$. Its only zero diagonal coefficient is at $(0,0)$. Equivalently the map
$`V\mapsto-\mathcal L^*V+\mathbf1\mathrm{tr}(\rho V)`$
is invertible at zero and for all positive $a$. The limiting solution is $Y=S_z+S\mathbf1$, as direct substitution shows. Hence $b^2=2\mathrm{tr}Y\to dn$, proving the expansion by (6). The inverse of the displayed finite matrix depends rationally on $a$, as does $\rho$. Thus $F-1$ is a nonzero rational function, with only finitely many positive zeros. Since $a$ increases strictly with speed at fixed resonant drive, every open stable interval, however close to the fold, contains speeds with $F\ne1$.

For any **fixed** $`0<\eta<1`$, put $s=\sqrt{1-\eta^2}$. Then

```math
\lim_{n\to\infty}\frac{\log W}{n}
=2(\mathrm{arctanh}s-s)=:\Phi>0,\qquad
\limsup_{n\to\infty}\frac{\log|F-1|}{n}\le-\Phi . \tag{11}
```

For $`0<s<1/4`$ the latter limit exists and equals $-\Phi$, with $`F>1`$ eventually. Thus even below threshold, exact equality does not follow from large finite spin.

To see this, each squared entry $|(aC)_{ij}|^2$ for $i\le j$ is the product of $\ell(d-\ell)/a^2$ for $`i<\ell\le j`$. The logarithm divided by $n$ differs uniformly by $O(\log(n+1)/n)$ from

```math
\int_{i/n}^{j/n}\log\!\left(4x(1-x)/\eta^2\right)\,dx .
```

Indeed the $\log x$ sum uses right endpoints and the $\log(1-x)$ sum left endpoints. On interior cells monotonicity bounds the total error by telescoping, and the endpoint singular cells each cost $1/n$. The unique maximizing interval runs from $(1-s)/2$ to $(1+s)/2$, where the integrand changes sign. Integration gives $\Phi$. There are only $d^2$ entries, hence (11) by (7). The normalized squared entries concentrate in any fixed neighborhood of the maximizing endpoints by compactness and the strict maximum. It follows that $m/n\to s$. In a small rectangle around those endpoints all indices satisfy $`i<j`$ and the product factors into a row and a column factor. Thus the rectangle is rank one and captures $1-o(1)$ of the squared norm. The largest squared singular value of $C/\sqrt Z$ tends to one and $\mathrm{tr}\rho^2\to1$. The lower bound in (6) now gives
$(W-d)(F-1)/d^2\ge 1-4s-o(1)$, proving the sharpness claim.

## 3. Finite windows and nonzero frequencies

The zero-frequency identity alone could miss a narrow structure in the measured band. Here are two separate controls for the same fixed-speed model. Write $R=\sqrt\delta/(1-\sqrt\delta)$. The trace norm in (4) obeys

```math
\|E\|_1 \le 2p+2a\sqrt p=2rR
```

by $`\|C\|_1\le\sqrt{dZ}`$. For a dimensionless counting time $T$ write $`F_T=\mathrm{Var}N_T/(rT)`$. Integration by parts in (2) replaces $E$ in (9) by
$`E-T^{-1}\int_0^T e^{t\mathcal L}E\,dt`$.
The evolution contracts trace norm on Hermitian matrices by positivity and trace preservation applied to their positive and negative parts. Both terms have zero trace. Discard the scalar part of $Y$ in $X$ and apply (10) to obtain

```math
 |F_T-1|\le 8(n+2dM^2)R \qquad(T>0). \tag{12}
```

No lower bound on a mixing rate was used in this step.

For the spin spectrum define $F(\nu)=Q(\nu)/q$ in (1)–(2), using physical angular frequency and the lag conversion $t_{\rm physical}=t/\Gamma$. We claim

```math
\begin{split}
L&=\frac da\left[1+2(1+\sqrt d)M\right],\\
\sup_\nu|F(\nu)-1|&\le
8 L^2(d^2/4)\,[1+\log(M\sqrt Z)]\,R .
\end{split} \tag{13}
```

Here is a proof that controls the correlation time. Except for its largest singular value, all singular values of $C$ are at most $d/a$. In fact the indices where $\sqrt{j(d-j)}/a\ge1$ form an interval $[l,h]$. If empty, all entries have magnitude at most $1/a$. Otherwise put $t_0=1$ and $`t_j/t_{j-1}=\sqrt{j(d-j)}/a`$. On the rectangle $i\le h,\ j\ge l-1$ use the rank-one matrix $`-t_j/(a t_i)`$ and set it to zero elsewhere. It agrees with $C$ on the upper triangle there. Below that diagonal its magnitude is at most $1/a$ by monotonicity on the interval, and any missed upper-triangular product is at most $1/a$ in magnitude. Hence the remainder has norm at most $d/a$. Restricting to the kernel of the rank-one matrix proves the singular-value claim.

For a centered Hermitian $V$, let $D=[A,V]C$ and let $e$ be a unit right singular vector of $A$ for its smallest singular value, hence a leading left singular vector of $C$. Set $\widetilde V=V-\langle e,V e\rangle\mathbf1$. By (10),
$`\|\widetilde V\|_2\le(1+\sqrt d)M\|D\|_2`$.
Writing $\Pi=|e\rangle\langle e|$, the component $(\mathbf1-\Pi)\widetilde V C$ has norm at most
$`(d/a)\|A\widetilde V C\|_2=(d/a)\|\widetilde V+D\|_2`$
since $A$ is bounded below by $a/d$ on $e^\perp$ and maps the singular directions orthogonally. The other component equals $\Pi\widetilde V(\mathbf1-\Pi)C$, with norm at most $`(d/a)\|\widetilde V\|_2`$. Centering minimizes the squared norm over scalar shifts, so

```math
 \|VC\|_2\le \|\widetilde V C\|_2\le L\|D\|_2.
```

Apply (8) to $`V_t=e^{t\mathcal L^*}(K-r\mathbf1)`$. The derivative of $`\|V_t C\|_2^2`$ is $`-\|[A,V_t]C\|_2^2`$. It follows that

```math
 \|V_t\|_{\rm op}\le(d^2/4)\min\{1,M\sqrt Z\,e^{-t/(2L^2)}\}.
```

Indeed $0\le K\le(d^2/4)\mathbf1$, the dual evolution is positive and unital, and $`V_t=(V_t C)A`$. Since $M\sqrt Z\ge1$, integration of this minimum and $`|\mathrm{tr}(V_t E)|\le\|V_t\|_{\rm op}\|E\|_1`$ in (2) prove (13). It bounds any normalized nonnegative average of the corrected spectrum as well.

## 4. A fold inside the controlled regime

Keep $`\omega=\omega_0=|\mu_0\gamma|H_0`$ and vary $\beta$ by changing gas pressure. Set

```math
u=v/\omega,\qquad c_0=h/(\alpha H_0),\qquad
\eta=c_0/(1-u),\qquad
\beta_*=q\alpha S c_0^2 .
```

Using the exact rate (4), the spin torque and the drag required for equilibrium are

```math
 \bar\tau(v)=\omega\beta_*\frac{1-\delta}{1-u},\qquad
 \beta_{\rm eq}(u)=\beta_*\frac{1-\delta}{u(1-u)} . \tag{14}
```

In particular the location in $u$ of a pressure fold is independent of the unknown $q$. Varying $u$ changes $a$, so the rate correction must be differentiated too. From the weights in (5),

```math
 \delta'=\frac{2m\delta}{1-u},\qquad
 m'=-\frac{2\mathrm{Var}_w(k)}{1-u},
```

where primes here mean $u$ derivatives and the probabilities are $w_k/W$. Put $h_1=\delta m/(1-\delta)$. Then

```math
 g(u):=u(1-u)(\log\beta_{\rm eq})'=2u-1-2u h_1,\qquad
 \frac{\epsilon}{\beta}=-\frac{g(u)}{1-u}. \tag{15}
```

The last equality follows by differentiating $\bar\tau(\omega u)=\omega u\beta_{\rm eq}(u)$ along the equilibrium curve, then evaluating the restoring slope at fixed drag.

Use $h=10$ A/m, $H_0=2.6\times10^6$ A/m and $\alpha=6.7\times10^{-5}$ from [Sato et al., Sec. IV B](https://arxiv.org/html/2306.12193v2). These are treated as nominal model inputs. Our scan in drag is a choice of operating path, distinct from the paper's frequency scan. For $0.49\le u\le0.51$,

```math
 c_0=50/871,\qquad 1/9<\eta<1/8,\qquad
 W\ge w_n\ge H_n=(n!)^2(16/n)^{2n}.
```

At $n=32$, $`33/H_{32}<10^{-50}`$. Since
$`H_{n+1}/H_n=256(n/(n+1))^{2n}>256/9>28`$,
we have $`\sqrt\delta<10^{-25}5^{-(n-32)}`$ throughout for $n\ge32$.

In particular $`0<h_1\le2n\delta`$, $|h_1'|\le12n^2\delta$ from the derivative formulas and $0\le k\le n$. Hence $`g'>1`$, $`g(1/2)<0`$ and $`g(0.51)>0`$. There is a unique nondegenerate minimum of $\beta_{\rm eq}$ in this interval at $`0<u_f-1/2<10^{-46}`$. The total torque varies with drag with nonzero derivative $-v$, so this is a saddle-node of the scalar dynamics. The lower-speed side is stable by (15). For example, at $u=0.49$ the ratio $\epsilon/\beta$ is between $2/51$ and $2/51+10^{-46}$, giving about $650$ times the zero-frequency power gain relative to bare drag. This comparison does not require operating exactly at the fold.

For detail on the numerical bounds, $M\le d$, $`d/a<19`$, $1+\sqrt d\le6\sqrt d/5$ and $L\le50d^{3/2}$. All ladder ratios $\sqrt{j(d-j)}/a$ are at most $10$, so $W\le d^2 10^{2n}$ and $\log(M\sqrt Z)\le\log(11d)+n\log10\le4d$. In (7) use $4d^4/(H_n-d)$. In (12) and (13) use the above bounds and $`\sqrt\delta<10^{-25}5^{-(n-32)}`$. The resulting bounds decrease from $n=32$ since the polynomial growth per step is at most $`(34/33)^6<5`$ (for the term $n+2d^3$, use $n=d-1$ or bound its two terms separately). Substitution gives the table. The estimates hold for the spin input across the interval. Their use in (1) requires the stable linear regime.

## 5. Comparison and experimental interpretation

* [Sato et al.](https://arxiv.org/html/2306.12193v2) already assume $q=\hbar$ in Eq. (33), distinguish the self-pair and the regular correlation in Eq. (44), and give the mechanical gain in Eqs. (48)–(56). Their spectrum in Eq. (52) is doubled relative to (1). With their input terms the answer to (1) is $`(S_2+S_3)/(\beta v)`$. Equations (54) and (58) give $S_2/(\beta v)=\hbar$ exactly within their approximation. In reading Eq. (59) the extra $\epsilon^{-2}$ belongs to the filtered rotation spectrum. The torque term $S_2$ as defined in Eq. (54) carries no such gain.
* There is a quantitative difference for **distinct events**. At resonance for $`0<\eta<1`$ their Eqs. (18)–(20), (29) give $\tau_1=i(1+s)/\eta$ and $\langle S_z\rangle=-Ss$ on the negative-spin solution. Inserting those into (57) and dividing by (54) gives

```math
  \frac{S_3}{S_2}=-\frac{8}{1+|\tau_1|^2}=-4(1-s).
```

  At $u=1/2$ in (14) this is between $-0.02646$ and $-0.02645$. It stays finite at fixed $\eta$ as $S$ grows. In the same resonant spin Lindblad model the exact corresponding ratio is $F-1$, exponentially small by (11). Thus this approximation to the regular correlation is not asymptotically valid along this path. In particular a correction of that size should not be subtracted on the basis of (57) in this regime. The preprint drops diffusion terms in obtaining (17) and in Appendix A. Accuracy for the mean alone does not control the difference of two large terms in a connected covariance. The comparison concerns the preprint formulas, with the master equation taken as given.
* [Ahrens and Vinante, Phys. Rev. Lett. 136, 146703 (2026)](https://doi.org/10.1103/hdh6-r1gy) infer intrinsic spin properties from coupled librations in a superconducting trap. Their [experimental protocol](https://arxiv.org/pdf/2504.13744) does not supply the driven steady speed, drag, response and torque noise needed here.

For a measured positive residual, one practical test is to bound the inferred numerator of (1) in $`[D_-,D_+]`$ and the mean torque in $`[M_-,M_+]`$, with positive endpoints and uncertainties propagated through the calibrations. If $`|F(\nu)-1|\le e<1`$ over the band, the resulting interval for a single channel is

```math
 \frac{D_-}{M_+(1+e)}\le q\le \frac{D_+}{M_-(1-e)}.
```

There is also a quantitative version of channel dominance. Suppose the primary count bound still holds, and the additional torque has absolute mean at most $`f<1`$ times the primary mean and spectral power at most $`b_0^2<1`$ times the primary power, with $b_0\ge0$. Cauchy-Schwarz on Fourier amplitudes bounds the total power between $(1-b_0)^2$ and $(1+b_0)^2$ times the primary power, even with cross correlations. Thus one may multiply the lower endpoint by $(1-f)/(1+b_0)^2$ and the upper by $(1+f)/(1-b_0)^2$. This requires separate bounds on the additional torque. A rare channel with large impulses may dominate the second moment.

Compare the interval with $\hbar$ across several stable speeds, checking for excess low-frequency noise, changes in drive phase or amplitude, detuning, other angular momentum sinks and reverse transitions. The very small bounds here do not cover detuning, spin heating, other jump operators changing the primary statistics, multiplicative feedback, nonlinear excursions or a breakdown of the frozen-speed approximation. The near-zero residual alone cannot separate an unknown $F$ from $q$. No driven-rotor measurement was supplied, so the empirical question in [PC-7672](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7672) remains open.

## Reproducible checks

Run `python3 verify_all.py` in the deliverables directory. The verifier uses rational matrices in the basis $|j\rangle/\sqrt{\binom nj}$ so that lowering and raising have entries $j$ and $n-j$. It solves the original stationary equation and $\mathcal L W_1=-E$ with $\mathrm{tr}W_1=0$, obtaining $F=1+2\mathrm{tr}(\mathcal J W_1)/r$ by integrating the positive-lag state. It compares this with the separate dual solve in (6) for 33 finite systems, checks the bounds and fold constants, and tests a synthetic calibration with intentional errors. These finite computations check the derivation and constants. The proof above supplies the statements for all sizes. The companion transcript is the unedited standard output of the verifier.
