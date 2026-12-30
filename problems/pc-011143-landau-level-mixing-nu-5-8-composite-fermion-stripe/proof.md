# Opposite mixing shifts of a density pole at 5/8 and 3/8

**Partial Result for [Physics Commons PC-11143](https://openrsi.foundation/openrsi-physics/commons/p/PC-011143/)**

## 1. Question and scope

Can a soft mode at 5/8 tell us how Landau-level mixing acts on stripes? There are two complications. A finite system can have a level crossing invisible to the density. And a density probe can see a wavelength quite different from one inferred from the composite-fermion (CF) picture. Here I resolve the wavevector, compute the first mixing coefficient including infinitely many virtual levels, and vary the one-particle spectrum independently of the lowest-level interaction.

The motivation is the [transport experiment](https://arxiv.org/html/2512.12913v1), especially its discussion of softening, overscreening and the nonlinear hole fan. At 5/8 the reverse-field CF count is $\nu/(2\nu-1)=5/2$. A useful control in a spin-polarized carrier Landau level is the exact particle–hole (PH) partner 3/8. [Prior CF calculations](https://doi.org/10.1103/PhysRevB.66.085336) motivate stripe competition. [Lowest-level DMRG, Fig. 2 and accompanying text](https://arxiv.org/pdf/cond-mat/0311213) distinguishes periods near $4\ell$ and $10\ell$ at 3/8. This motivates testing more than the smallest momentum. [Perturbative mixing theory](https://arxiv.org/abs/1302.3896) already includes two- and three-body interactions. [Nonperturbative pairing calculations](https://arxiv.org/abs/2211.07335) concern other fillings. These sources provide context. No numerical input from them enters the certificate.

The result here is a local finite-volume spectral and susceptibility calculation. It gives a sign test for the direction in which the pole moves, a regime where scalar dispersion changes cannot reverse that sign, and an explicit reversal outside that regime. It cannot by itself identify long-range order.

## 2. Model and theorem

Use magnetic length $\ell=1$ and Coulomb energy $E_C=1$. Take $M=16$ fluxes, zero boundary twists, a rectangular torus of area $2\pi M$ and aspect $a=L_x/L_y$. Take $N=10$ or $6$ indistinguishable spinless fermions. The model in Coulomb units is

$$
 H=\kappa^{-1}T+V_w,\qquad T=\sum_i d_{n_i},\qquad d_0=0,\quad d_1=1,\quad d_n\ge c n\ (n>0),\quad c>0,
$$

with finite $d_n$, fixed oscillator wavefunctions, and $\kappa=E_C/\Delta_1>0$. The harmonic fan means $d_n=n$. The pair interaction with neutralizing zero mode removed is

$$
 V_w=\sum_{i<j}\sum_{q\ne0}v_q e^{i q\cdot(r_i-r_j)},\qquad
 v_q=\frac{e^{-w|q|}}{16|q|},\quad
 q=(u\sqrt{\pi/(8a)},v\sqrt{\pi a/8}),\quad (u,v)\in\mathbb Z^2 .
$$

Use $w=0$ (bare Coulomb) or $1$ (one [Zhang–Das Sarma](https://doi.org/10.1103/PhysRevB.33.2903) softening length in these units). The latter is a model choice. It is independent of any measured well width. For $w=0$ the sum denotes the periodic Coulomb form, specified also by the split in §7.

Label orbitals by $j$ modulo 16. Use $K=\sum j\pmod{16}$ and parity $p=\pm1$ under simultaneous shift by eight orbitals, including the fermion sign. Write $E_p$ for the bottom in $K=1$ at $N=6$ and its PH-related $K=7$ at $N=10$. At $\kappa=0$ take the projected energy. Define the **signed** splitting $F_N=E_+-E_-$. The positive gap within the doublet is $|F_N|$. All energies and density weights below refer to the entire cell.

### Theorem

For each interaction there is exactly one projected zero $a_*$ of $F_N$ within $10^{-30}$ of the corresponding center in the table. This is a local uniqueness statement. Both fillings have the same zero. At this aspect the two states are the ground doublet apart from eightfold magnetic translations. Each state is simple in its block. The other projected eigenvalues are higher by more than 0.00099.

| $w$ | Center | $A=\partial_a F_N(a_*,0)$ |
|---|---|---|
| 0 | 1.298324451766600870723895648406049855 | $[-0.027956,-0.027955]$ |
| 1 | 1.229674001743813084623346247525682771 | $[-0.026182,-0.026181]$ |

For bounded real $z$ and fixed fan,
$$
 F_N(a_*+z\kappa,\kappa)=\kappa(Az+B_N)+o(\kappa).
$$
Consequently a crossing persists locally and its first displacement per unit mixing is $-B_N/A$. For the harmonic fan the enclosures are

| $w$ | Filling | $B_N$ | $-B_N/A$ |
|---|---|---|---|
| 0 | 3/8 | $[-0.001447,-0.001285]$ | $[-0.052,-0.045]$ |
| 0 | 5/8 | $[0.004874,0.005035]$ | $[0.174,0.181]$ |
| 1 | 3/8 | $[-0.00037224,-0.00037223]$ | $[-0.014218,-0.014217]$ |
| 1 | 5/8 | $[0.00185962,0.00185963]$ | $[0.071028,0.071029]$ |

In both interactions $B_{10}>0>B_6$ for **every** fan with $d_n\ge n/3$ and $d_1=1$. If instead $d_2=2/t$ and all other gaps stay harmonic, $B_{10}$ decreases strictly for $1\le t<\infty$ and changes sign exactly once. Its zero is in $(22,27)$ for $w=0$, in $(17,19)$ for $w=1$. In this family $B_6$ stays negative. The small second gap here is an intentional test of the mechanism. The limit is $\kappa\to0$ at fixed $t$.

For the physical number density $\rho_r=\sum_j e^{2\pi i r x_j/L_x}$ let $W_r=|\langle +|\rho_r|-\rangle|^2$ in the projected crossing doublet. For odd $r$ define $\chi_r$ as the sum of the negatives of the second ground-energy derivatives with respect to separate real sources multiplying $\operatorname{Re}\rho_r$ and $\operatorname{Im}\rho_r$, at zero source in the indicated $K$ sector. Then, away from $Az+B_N=0$,
$$
 \lim_{\kappa\downarrow0}\kappa\chi_r(a_*+z\kappa,\kappa)
 =\frac{2W_r}{|Az+B_N|}.
$$

| $w$ | $W_1$ | $W_3$ | $W_5,W_7$ individually |
|---|---|---|---|
| 0 | $[0.19308,0.19310]$ | $[1.5399,1.5400]$ | $<0.0002$ |
| 1 | $[0.17530,0.17532]$ | $[1.2902,1.2903]$ | $<0.0002$ |

Thus the response is stronger by a factor exceeding seven at $L_x/3$ than at $L_x$. Here $L_x=\sqrt{32\pi a_*}$, about 11.1 to 11.5 magnetic lengths. At either filling the two Fourier probes see the **same** pole. For instance at $z=1$ the 5/8 harmonic susceptibility exceeds its projected value at the same detuning to leading order, while the 3/8 susceptibility is reduced. At $z=-1$ the directions reverse. For each of these probes the comparison follows by replacing $|Az+B_N|$ by $|Az|$ for the projected reference. Taking $z=0$ instead, mixing opens a gap. There is no geometry-independent enhancement inference from this crossing.

## 3. Representation, symmetries and the weak-mixing limit

I use the usual flat continuum Landau representation as part of the model. Explicitly the one-body space is a 16-dimensional guiding-center space times a harmonic oscillator. The guiding-center exponential acts by
$$
 U_q|j\rangle=e^{2\pi i u(j+v/2)/16}|j+v\rangle .
$$
The cyclotron exponential is the Weyl displacement of parameter $(-q_y+i q_x)/\sqrt2$. Its matrix element from the vacuum to $n$ is $e^{-|q|^2/4}((-q_y+i q_x)/\sqrt2)^n/\sqrt{n!}$ by normal ordering. These conventions give opposite Weyl phases, so their product represents ordinary position exponentials. Equivalently, in Landau gauge one periodizes plane waves with momenta $2\pi(j+16m)/L_y$ and oscillator centers at those momenta, summing over $m\in\mathbb Z$. The $y$ integral shifts $j$ by $v$ and the midpoint of the centers supplies the phase above. The local lowest-level condition in a symmetric gauge is a holomorphic function times $e^{-|z|^2/4}$, up to complex conjugation under orientation reversal. This follows by integrating $(\partial_{\bar z}+z/4)\psi=0$. The latter local fact is used for a Coulomb tail bound.

All pair terms preserve $K$ and commute with the simultaneous unit shift $X$. This shift takes $K$ to $K+N$. Thus the two representatives $K=0,1$ suffice for six particles, and $X^8$ acts within each. On a determinant with $b$ occupied low-eight orbitals its sign is $(-1)^{b(6-b)}=(-1)^b$. Project onto parity $p$ by taking normalized two-term orbits with this relative sign times $p$, keeping a singleton exactly when allowed. This exhausts the Hilbert space, including all center-of-mass copies. The eight translates of any such joint eigenvector have distinct $K$.

In the lowest Landau level (LLL), PH conjugation is antiunitary and interchanges creation and annihilation. Reordering a Hermitian two-body operator after this interchange recovers the two-body term by Hermiticity, plus a constant and a one-body term. For translation-invariant interactions the latter commutes with both the guiding-center clock and the unit shift, hence is scalar on one-particle space. It drops out of splittings. The PH map complements masks with sign equal, up to a global sign, to $(-1)^{\sum j}$ by fermionic reordering. This is constant in each $K$. It sends $K$ to $120-K$ modulo 16 and preserves parity since the permutation by eight has positive determinant. Thus the same real coefficient vectors work at the two fillings, in complementary bases. This argument also applies to each two-body mixing contribution below. It need not hold for terms involving a third particle.

Let $P_0$ project all particles onto the LLL and $Q=1-P_0$. Elimination of $Q$ gives, to first order in Coulomb units,
$$
 H_0=P_0 V_w P_0,\qquad H_1=-P_0V_w Q (QTQ)^{-1} QV_w P_0 .
$$
In detail, in the bounded low-energy window at energy $E$ the Schur complement subtracts
$$
 \kappa P_0 V_w Q \big[QTQ+\kappa Q(V_w-E)Q\big]^{-1} Q V_w P_0 .
$$
On $Q$, sandwich the bracket perturbation by $(QTQ)^{-1/2}$. It is bounded uniformly in a compact neighborhood of the aspect in question. Its Neumann expansion gives the displayed formula with $O(\kappa^2)$ remainder. Here and below the fan is held fixed.

For clarity, the analytic inputs justifying this argument in the infinite oscillator space are the two-dimensional Sobolev embedding $H^1\subset L^p$ for finite $p$ on a bounded regular domain, the closed semibounded form theorem, the spectral theorem and the min–max principle. For bare Coulomb the short part of §7 is in $L^{3/2}$ in one position at fixed other position, uniformly, with norm tending to zero with its range. Hölder and the $L^6$ embedding on local gauge patches bound its form by that norm times a constant times the magnetic kinetic form plus the norm squared, integrating the other positions last. Patch constants can be chosen uniformly here. The magnetic kinetic form is controlled by $T+1$ since $d_n\ge cn$. The remaining smooth part is bounded. This proves the claimed form bound and defines the Hamiltonian for small mixing. Moreover the sandwiched interaction is continuous in $a$ in operator norm. To see this, make the short part uniformly small, truncate the smooth Fourier series, and use strong continuity of each oscillator displacement between compact factors $(T+1)^{-1/2}$. Compactness follows from finite flux and the lower growth bound. The split is unnecessary at $w=1$. On LLL fermions $V_wP_0$ even takes values in $L^2$ since each wavefunction vanishes on coincidences.

Equivalently one can count the low states by the inertia of this Schur complement, since the eliminated block is positive for bounded $E$ and small positive $\kappa$. The isolated lowest eigenvalue in each of the two parity blocks therefore has first correction $\langle g_p,H_1g_p\rangle$, with $g_p$ the normalized projected ground vector there. This follows by projecting the perturbed eigenvector equation off $g_p$ and using the block gap to bound that component by $O(\kappa)$. The $Q$ component is also $O(\kappa)$. Distinct parities cannot anticross. It follows that
$$
 B_N=\langle g_+,H_1g_+\rangle-\langle g_-,H_1g_-\rangle .
$$
Continuity of these matrix elements and differentiability of the projected branches prove the expansion in §2. Opposite signs at $z=-B_N/A\pm\epsilon$ imply existence by continuity, for any fixed $\epsilon>0$ and sufficiently small $\kappa$. Any crossing tending to this root has displacement $O(\kappa)$ by transversality, hence the same first slope. No uniqueness claim for the full mixed problem is required.

The density with odd $r$ preserves $K$ and flips parity. On LLL masks it is diagonal with value
$$
 e^{-\pi r^2/(32a)}\sum_{j\ {\rm occupied}}e^{2\pi i rj/16}.
$$
In particular complementation just changes its sign. The two projected eigenvectors can be real. Thus the sum of squared matrix elements of the cosine and sine sources equals $W_r$. By the simple-eigenvalue second derivative formula (obtained by differentiating the eigenvector equation on the orthogonal complement), the partner contributes twice this sum, up to $o(1)$ in the numerator, divided by $|F_N|$. The rest is bounded since both probes have operator norm at most $N$ and the other states in the sector remain separated. This proves the susceptibility limit, even though at nonzero mixing one would need vertex corrections to compute its regular part. Source-induced transitions to other center-of-mass copies are excluded by $K$.

## 4. Matrix elements and computational reduction

For a total of $s$ oscillator quanta put
$$
 G_s(v,t)=\sum_{\substack{u\in\mathbb Z,\ v'\equiv v\ (16)\\ (u,v')\ne(0,0)}}
 v_q e^{-|q|^2/2}\frac{(q_y-iq_x)^s}{\sqrt{s!}}e^{2\pi i ut/16},
 \qquad A_s(v,t)=G_s(v,t)-G_s(t,v)
$$
where $q$ uses $(u,v')$. Pairing opposite $u$ makes $G_s$ real, and simultaneous inversion of both arguments multiplies it by $(-1)^s$.

From occupied $a_1<b_1$ to final guiding centers $c,d$ with $c+d=a_1+b_1$ modulo 16, set $v=c-a_1,\ t=c-b_1$. For final oscillator indices $p,s-p$ the ordered, antisymmetrized matrix element is
$$
 (-1)^p\,2^{-s/2}\sqrt{\binom{s}{p}}\, A_s(v,t).
$$
Indeed the direct phases from $q,-q$ give $u(a_1-b_1+v)=ut$ modulo 16. Exchanging the incoming particles interchanges $v,t$. The oscillator factors give the remaining multiplier. All subscripts on guiding centers are taken modulo 16.

* For $s=0$ keep $c<d$ and reject occupied final centers after removing the incoming pair. This constructs $H_0$. Differentiation with respect to aspect multiplies each Fourier summand before antisymmetrization by
$$
 \frac{(q_x^2-q_y^2)(1+w|q|+|q|^2)}{2a|q|^2}.
$$
The difference of derivative expectations gives $A$ by differentiating the simple eigenvalues.
* With just one excited particle, give it label $c$ and index $s\ge1$. Keep the LLL target $d$ only if free after removal. Apply $A_s$ with annihilations in order $a_1,b_1$ then creation at $d$, taking the excited orbital first in the output order. Sum into the **same** output row whenever the remaining LLL mask and $c$ agree. Denote this real map by $Y_s$. The harmonic contribution to the splitting is
$$
 C_{N,s}=-\frac{\|Y_s g_+\|^2-\|Y_s g_-\|^2}{s\,2^s}.
$$
This coherent sum keeps Pauli blocking and interference between different incoming pairs. Squaring each pair separately would discard the induced many-particle term.
* If both particles are excited, the return must annihilate precisely them. The result is a two-body operator. Its harmonic matrix element for the same incoming and outgoing **LLL** pairs as above is
$$
 D_s(v,t)=-\frac{1-2^{1-s}}{2s}
 \sum_{j=0}^{15} A_s(j+v,j+t)\,A_s(j,j+v+t),\qquad s\ge2 .
$$
Indeed the intermediate first center is $j+c$. The sum over ordered positive indices supplies $\sum_{p=1}^{s-1}2^{-s}\binom{s}{p}=1-2^{1-s}$. Divide by two for ordered output orbitals. Coincident identical orbitals have zero amplitude by antisymmetry. Write $D_s$ without arguments for the difference of its many-body expectations, evaluated as the plus-parity value less the minus-parity value, at $N=6$. PH gives the identical difference at $N=10$.

For general fan the result is
$$
 B_N=\sum_{s\ge1}\frac{s}{d_s} C_{N,s}+\sum_{s\ge2} R_s D_s,\qquad
 R_s=\sum_{p=1}^{s-1}\frac{\binom{s}{p}}{2^s-2}\frac{s}{d_p+d_{s-p}}.
$$
In particular **all double excitations cancel** in the PH difference, including the slowly convergent ultraviolet contribution. For the harmonic fan the verifier encloses $B_{10}-B_6$ in $[0.006320084,0.006320085]$ at zero width and $[0.002231858,0.002231860]$ at unit width. A translationally invariant two-body softening within the carrier LLL alone cannot yield that difference.


## 5. Projected crossing certificate

Here and in §§6–8 the finite integer tests are part of the proof. The two rational centers are witnesses. Finding them need not be reproduced to certify them. The only matrix blocks for $N=6$ have orders 245 and 252 at $K=0$ and 252 and 252 at $K=1$. The masks specify the basis entirely. The sign of destruction or creation at orbital $i$ is $(-1)$ raised to the number of occupied positions below $i$ at that step.

At each center, the verifier constructs the blocks. The trial generator uses a Lanczos recurrence and a conjugate-gradient correction. It assumes no error theorem for either. For each $K=1$ parity it tests the trial pair $(f,g)$ by

* squared norm error below $10^{-40}$ in fixed point,
* maximum coordinate residual below $10^{-38}$ in fixed point,
* positive pivots for the rounded elimination of $H_0-(f+0.001)I+gg^T$.

In the other two blocks it uses the plus trial energy and omits $gg^T$. The two trial energies differ by less than $10^{-32}$.

Here is the inertia argument. Elimination works on the lower triangle at scale $2^{88}$, symmetrically interpreted. A Schur step with pivot $d>0$ subtracts the floor of $v_i v_j/d$ in integer units. The discrepancy from exact elimination is an additive trailing-block matrix of entry magnitude at most one unit. It can be put back into the original matrix at the same indices, because changes confined to a trailing block do not change earlier columns or their elimination. Thus the accumulated spectral-norm perturbation, including initial conversion of all terms, is at most $(252+4)252\,2^{-88}<10^{-20}$. The exact matrix is bounded below by $-10^{-20}I$ up to the much smaller construction errors below. On the complement of $g$ the added projector vanishes. Min–max allows at most one eigenvalue below $f+0.000999$. The true normalized residual is less than $10^{-34}$ by §6, so the spectral theorem both locates this one within $10^{-34}$ of $f$ and bounds the trial vector error, up to sign, by $10^{-30}$ (expand in the eigenbasis and use the separation). In the two blocks without deflation the same bound on the bottom applies directly.

For control between the center and either endpoint, useful crude bounds throughout $1.2\le a\le1.31$ are
$$
 \|H_0'\|<10^3,\qquad \|H_0''\|<10^5\qquad(N=6).
$$
To see this let $h=\max(|u|,|v|)$. Each of the $8h$ momenta on that shell has $q=|q|\ge h/2$, hence their $v_q$ sum is at most one. For $f_q=v_q e^{-q^2/2}$ the first derivative in absolute value is bounded by $(1+q+q^2) f_q$ and the second by $5(1+q+q^2)^2 f_q$. These follow by differentiating $q^2=C/a+Da$ with $C,D\ge0$. Absorb the polynomial into $e^{-q^2/4}$, using $(1+q+q^2)e^{-q^2/4}<6$ and $5(1+q+q^2)^2e^{-q^2/4}<500$ (maximize each monomial). Sum the remaining $e^{-h^2/16}$ by its integral, less than four, and multiply by 15 pairs. The magnetic translations in each term have norm one and are independent of aspect in the chosen basis.

Thus over radius $10^{-30}$ the operator changes by at most $10^{-27}$, preserving the claimed gap by min–max. Projection onto the old orthogonal complement in the new eigenvector equation gives vector error below $5\cdot10^{-24}$ including the trial error. Derivative expectations change by less than $10^{-18}$. The interval tests on $A$ give a strictly negative slope of magnitude greater than 0.026 throughout. The center splitting is below $1.1\cdot10^{-32}$, smaller than the guaranteed change to either endpoint. This proves existence and local uniqueness, and transfers the computed matrix elements to the exact root.

## 6. Arithmetic enclosure for the finite part

The verifier uses integer fixed point plus analytic error radii. All printed interval endpoints are rational with outward decimal rounding. Here are details of the radii, to make clear where precision matters. Write $U=2^{168}$, $\epsilon=1/U<3\cdot10^{-51}$. All divisions on scaled quantities lose less than one unit of the target scale. Integer square root on the scaled radicand rounds down. The floor of $U\pi$ is checked with the Machin identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ (by the tangent addition law) and alternating remainders. Trigonometric values on the 16-point grid use half-angle radicals.

**Momentum cutoff.** The implemented grid admits all $q<42$ and none above 44. The precise choice in this buffer has negligible effect. For $s\le900$ put $b_s(q)=e^{-q^2/2}q^s/\sqrt{s!}$. Its square is a Poisson mass of mean $q^2$. The bound
$$
 b_s(q)^2\le e^{s-q^2}(q^2/s)^s
$$
uses $s!\ge(s/e)^s$ (integrate $\log x$), with the limiting convention at zero. At $q=42$ the largest allowed amplitude is below $10^{-55}$, verified using $2.718<e<2.719$ from the exponential series. Beyond 42 its log derivative is $s/q-q<-20$. Sum the first 84 shells with the uniform bound and use $q\ge h/2$ for the geometric remainder. The discarded amplitude sum with $v_q$ weights is below $10^{-52}$. Even with one aspect derivative it is below $10^{-48}$, since the multiplier in magnitude is bounded by $1+q+q^2+s$ (differentiate the complex power too).

**Fixed-point entries.** On this grid $|u|,|v|\le88$. The components, $q$, and $q^2$ each have error below $10^{-46}$ by the square-root difference identity and $q\ge1/2$. For the exponential, divide the nonnegative argument by 4096, giving at most $1/4$. Taylor through degree 55 leaves less than $(1/4)^{56}/56!$. Each recurrent term has rounding error at most $2\epsilon$ accumulated before summation, since the multipliers are at most $1/4$. Repeated squaring twelve times with binary normalization keeps the exact significand near $[1/2,1]$ after each step. Even allowing $10\epsilon$ additional relative error per step the final relative error is less than $10^{-43}$ (the initial relative error is below $160\epsilon$, amplified by 4096, plus the argument error). The binary exponent is stored separately.

For clarity about large powers, the code advances the complex amplitude by $(q_y-iq_x)/\sqrt{s}$ **before** converting each contribution to the common fixed scale. Until $s$ passes $q^2$ the magnitudes grow. The starting significand after dividing by $16q$ exceeds $0.0006$. Each downward binary rescaling during growth restores maximum component at least $1/2$ up to a unit. Thus the normwise relative error of a step during growth is below $10^{-45}$ from the component and root errors and at most four units of absolute significand rounding. Complex multiplication here is a scaled isometry. After the peak, each exact step has norm at most one, so use absolute errors in unscaled physical units, also below $10^{-45}$ per step. A break for exponent greater than 168 after the peak discards computed magnitudes below $2\epsilon$ and the same error allowance covers the rest. Each contribution has absolute error less than $10^{-41}$, including conversion to the grid. There are fewer than 32,000 signed momenta. Summing, applying the trigonometric table (entries within $10\epsilon$), enforcing inversion symmetry and antisymmetrizing gives error below $10^{-35}$ per $A_s$ entry. For $s=0$ the exponential relative bound and $v_q\le1/8$ directly give the stronger $10^{-38}$ entry bound. Its aspect derivative has entry error below $10^{-33}$ using the displayed rational multiplier, $q^2\ge1/4$ and $q<44$.

Each six-particle column has at most $15\cdot16$ pair moves. Symmetry gives the same row bound, so the projected Hamiltonian error is below $10^{-35}$ in norm, including the two-term orbit compression. Dot products and matrix products sum integer products before the final shift. The residual, derivative and weight error budgets in §5 then follow. In particular $10^{-13}$ amply covers the slope and each density weight, including the transfer to the root.

**Mixing entries.** A bound for the norm of one pair's map to total $s$ is
$$
 L_s=\sum_{q\ne0}v_q b_s(q) \le 4\sqrt{s}+5,\qquad s\ge1 .
$$
For $h\le4\sqrt s$ sum the unit shell bounds. At larger $h$, $q\ge2\sqrt{s}$ and the Poisson bound gives $b_s(q)\le e^{-q^2/5}$, so the rest is below five by integrating $e^{-h^2/20}$. The pair norm bound follows also directly by normalizing the binomial oscillator amplitudes via $\sum_p2^{-s}\binom{s}{p}=1$, and the triangle inequality in momentum. For $s\le900$ this gives at most 125, and the corresponding derivative norm is below $4\cdot10^5$ by the multiplier bound on the retained grid and the tail estimate. The full map to a given single or double channel has norm at most $45\cdot125$, by first quantization and projection. Its change on the trial vector in passing to the root is below $4\cdot10^{-20}$ by §5 and the derivative bound.

For an explicit rounding check on these contractions, a single-excitation column has at most $45\cdot16$ moves and there are at most 504 columns. Even summing their absolute entry errors gives less than $10^{-28}$ on the output vector, including the shifts of each output row (at most $504\cdot720$ rows). For the double contraction there are at most $504\cdot240\cdot16$ products of two entries bounded by 250, times components of unit vectors. Grouping by displacement uses integer sums and one final division per $s$. These errors are below $10^{-24}$. The change of any squared norm is bounded by the sum of norms times the norm of the change. Hence $10^{-13}$ per signed coefficient $C_{N,s}$ or $D_s$ covers construction, contraction and displacement together. The verifier uses this radius even when summing many coefficients.


## 7. Bounding the infinite virtual spectrum

An estimate for a tail of a *single parity's* harmonic energy lowering also bounds the magnitude of the signed tail difference, since both lowerings are nonnegative. If the terms are reweighted by arbitrary factors in $[0,m]$, use $m$ times that estimate. This uses positivity separately for each parity. It does not require bounding the sum of absolute differences by the same estimate.

### Only one particle excited

The oscillator norm for a pair with all $s$ quanta on either one of the two particles has the additional factor $\sqrt{2/2^s}$. Thus above 72 the harmonic lowering is at most
$$
 2\cdot45^2\sum_{s>72}\frac{L_s^2}{s\,2^s}
 \le 2\cdot45^2\cdot25\cdot2^{-72}<10^{-15}.
$$

### Two excited particles, smooth part

By PH it suffices to bound the two-body difference on six particles. For labeled particles the subspaces with exactly the pair $i,j$ excited are orthogonal for distinct pairs. Only $V_{ij}$ reaches each such subspace. Consequently a bound on the **squared** tail norm for a pair is multiplied by 15, with denominator at least 901 for the harmonic fan above $s=900$.

For a single Fourier term the total oscillator count has Poisson law of mean $q^2$ by the binomial identity. For $q\le25$ the norm above 900 is at most
$$
 \sqrt{\exp(276)(625/901)^{901}}<4\cdot10^{-12}.
$$
Indeed apply Markov's inequality to the exponential of the count with exponent $\log(901/625)$. For $q>25$ use norm one. Either of the Fourier multipliers $e^{-q}$ or $\operatorname{erfc}(q/5)$ is bounded there by $e^{-q}$, using $\operatorname{erfc}(x)\le e^{-x^2}$ for $x\ge0$ (shift the Gaussian integration variable). With the shell bound the smooth pair tail norm is at most
$$
 50\cdot4\cdot10^{-12}+53 e^{-25}<10^{-8}.
$$
Here the shells above 50 contribute a geometric sum with ratio $e^{-1/2}$. For $w=1$ this finishes the bound, giving a harmonic tail smaller than $10^{-15}$.

### Two excited particles, bare Coulomb

For $w=0$ use the smooth multiplier $\operatorname{erfc}(q/5)$ just bounded. Up to a constant, the remainder in real space is
$$
 W(r)=\sum_{b\in\mathcal L}
 \frac{\operatorname{erfc}(5|r+b|/2)}{|r+b|},
$$
where $\mathcal L$ is the torus period lattice. Indeed in the planar transform with inverse measure $d^2q/(2\pi)^2$, write $2\pi\operatorname{erf}(q/5)/q$ as $4\sqrt\pi\int_0^{1/5}\exp(-t^2q^2)\,dt$. Gaussian inversion gives the displayed single-image kernel. Periodizing by integration over translated cells gives exactly the nonzero Fourier coefficients after division by area. Removing the constant has no excited matrix elements. Replacing $1/5$ by a smaller positive range gives the smooth approximation used in §3, with short part tending to zero in $L^{3/2}$ by scaling and the Gaussian image bound.

The following use of the exchange hole avoids a divergent absolute Fourier sum. For a normalized LLL orbital vanishing at $x$,
$$
 |\psi(y)|\le \operatorname{dist}(x,y)/\sqrt{11}.
$$
At any point choose a local symmetric gauge on a radius-three disk, which embeds because the shorter side exceeds eight. In the local expansion $e^{-|z|^2/4}\sum a_m z^m$, orthogonality gives
$$
 1\ge |a_1|^2\,4\pi\left[1-(1+9/2)e^{-9/2}\right]>11|a_1|^2
$$
when $a_1\ne0$. The unit directional covariant derivative at the center has magnitude $|a_1|$. Integrate along a shortest path with parallel transport to obtain the bound.

Fix one fermion at $x$ in either normalized six-particle LLL state. Wherever its one-particle density $\rho(x)$ is nonzero, the remaining normalized antisymmetric state lies in the exterior power of the one-particle subspace vanishing at $x$ by antisymmetry. Its conditional density at $y$ is bounded by the squared norm of evaluation there on this subspace. Indeed occupation of each normalized orbital is at most one by the fermionic anticommutation relation, so the one-body density matrix is bounded by the identity. The orbital estimate therefore gives $\rho(y\mid x)\le\operatorname{dist}(x,y)^2/11$ without a factor of five.

Use the centered cell and write $r=y-x$. Then $|r|W(r)$ is bounded by the sum of $\exp(-25|r+b|^2/4)$ over images. Noncentral images in max-index shell $h$ have distance at least $8(h-1/2)$, so their total is at most $\sum_{h\ge1}8h e^{-400(h-1/2)^2}<10^{-40}$. The integral of the square of the central Gaussian over the plane is $2\pi/25$. Including all cross terms costs less than $10^{-4}$ on area $32\pi$. Hence
$$
 \sum_{i<j}\|W_{ij}g_p\|^2
 =\frac12\int \rho(x)\rho(y\mid x)W(y-x)^2\,d^2x\,d^2y
 \le\frac3{11}(2\pi/25+10^{-4})<0.069 .
$$
Orthogonal projection onto the pair tails only decreases this bound. Add the smooth part in the direct-sum norm over pairs, then divide the squared norm by 901. This gives
$$
 \frac{(0.263+4\cdot10^{-8})^2}{901}<8\cdot10^{-5}.
$$
This is the larger uncertainty in the two bare-Coulomb slopes. It cancels from their difference.

## 8. Dispersion test and numerical checks

Let $e_1=10^{-15}$ and $e_2=10^{-15}$ for $w=1$ or $8\cdot10^{-5}$ for $w=0$, denoting the bounds in §7. Add these to the interval sum over 72 single and 899 double coefficients for the harmonic result. For the uniform sign result set $\sigma_{10}=1,\ \sigma_6=-1$. Since $s/d_s$ and $R_s$ are at most three and the $C_{N,1}$ and $D_2$ factors are exactly one,
$$
 \sigma_N B_N\ge
 \sigma_N(C_{N,1}+D_2)
 -3\left(\sum_{s=2}^{72}|C_{N,s}|+\sum_{s=3}^{900}|D_s|+e_1+e_2\right).
$$
With the rounding allowances the right side exceeds $10^{-4}$ in all four cases. In particular the sign is controlled by processes accessing the first excited level. The contribution from a single particle there at 5/8 alone is about 0.005771 for zero width and 0.002116 for unit width.

For the isolated second-level test only $C_{N,2}$ changes its single-excitation multiplier, to $t$. For the doubles $R_2=1$, $R_4=(4+3t)/7$ and for $s\ge3,\ s\ne4$,
$$
 R_s=1+\frac{s(s-1)}{2^s-2}\left(\frac{st}{(s-2)t+2}-1\right).
$$
The prefactor counts ordered splittings with an index two. Thus for these $s$, $1\le R_s\le s/(s-2)$ and $0\le R_s'\le2/s$ at $t\ge1$. The tails and their derivatives converge uniformly there after removing the explicit affine terms, by the bounds on nonnegative lowerings. The verifier bounds the derivative of the signed splitting coefficient from above by
$$
 C_{N,2}+\tfrac23\max(D_3,0)+\tfrac37D_4+
 \tfrac25\sum_{s=5}^{900}|D_s|+\tfrac{2}{901}e_2.
$$
It is strictly negative in all four cases. At 5/8 and $w=0$, evaluating at 22 and 27 gives intervals respectively above $0.00056$ and below $-0.00027$. At $w=1$, the tests at 17 and 19 give intervals above $0.000044$ and below $-0.000183$. The tail multiplier at all these points is at most $901/899$. This proves the unique reversals. As the second gap collapses the perturbative domain can shrink. There is no claim of uniform accuracy in $\kappa$ in that limit.

### Reproduction and checks

Run the command in the README. The verifier constructs its own matrices and uses no input tables or external services. It also checks the $s=2$ double contribution in the softened model directly at 5/8 by accumulating amplitudes for two distinct excited orbitals in level one on ten-particle masks. The ordered pair factor squared is $1/2$ for a fixed ascending output and the energy denominator is two. The result must match the PH-transferred contraction within $10^{-20}$ in the finite arithmetic.

Nine negative controls deliberately corrupt an eigenvalue, remove deflation, double a vector, exchange the wavevector probes, break matrix reciprocity, copy the six-particle single sector to ten particles, omit the first single channel, reverse the single resolvent sign, or halve the double amplitudes. Each must fail its corresponding check. These are tests of the implementation. The mathematical enclosure also depends on the derivations above, particularly the continuum tail and the fixed-point error analysis.

## 9. Remaining gap for the experimental question

The result is a carrier calculation with no assumption of an effective two-body CF force. A shift of this pole can come with enhancement or suppression of the static response according to detuning. The stronger short-period residue cautions against identifying it solely with the third CF level. The two harmonics can mix in a small cell, and the calculation uses a deliberately tuned aspect. It neither extrapolates in area nor compares bulk stripe, nematic, paired and uniform free energies. A density pole at nonzero wavevector also cannot diagnose a uniform orientational instability on its own.

A GaAs calculation needs realistic spinor and subband form factors and virtual energies, control beyond weak mixing, and size and shape dependence of competing states. Changing only the scalar gaps in this theorem leaves all wavefunctions fixed. The PH control at 3/8 is distinct from comparing holes and electrons at 5/8. Neither the experimental ordering scale near 100 mK nor the transport contrast or its absence in electron samples follows from this finite-cell energy derivative. The strong-mixing explanation in the card remains open.

