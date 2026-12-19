# PC-2032. A frequency-only increase of the d-wave transition at equal dressed pair bubble

## Result and scope

**Yes, for a microscopic reduced pairing model.** Consider spinful electrons with square-lattice patch momenta, a fixed separable singlet attraction with form factor $`d_k=\cos k_x-\cos k_y`$, and dynamical magnetic Ising variables. Change just the tunnelling energy $\Omega$ of the magnetic variables from $L=1$ to $H=8$. The same Fourier component of the magnetic moment scatters electrons on both kinds of electronic transitions used below. All electronic energies, bare magnetic operators, momentum transfers, the strength $g$ of spin exchange and the pairing constant stay fixed.

In units with $k_B=1$ and uncoupled $T_c=1$, for **every** $`0<g\le 10^{-12}`$ the two thermodynamic transitions obey

```math
\begin{split}
 -0.0118 &< (T_{c,L}-1)/g^2 < -0.0116,\\
  0.0135 &< (T_{c,H}-1)/g^2 <  0.0137.
\end{split} \tag{1}
```

There is a common $`1.005<T_*<1.020`$ with **exactly**
$`\Pi_L(T_*)=\Pi_H(T_*)`$, where $\Pi$ uses the exact normal one-electron propagators on both lines. The magnetic vertex contribution is negative at $L$ and positive at $H$, even at this matching temperature. The transition gain in the main example is $(0.0252729\ldots)g^2+O(g^4)$. The explicit range for $g$ comes from coarse operator norm bounds. It establishes existence and gives a very small guaranteed effect.

The main example conserves the equal-time magnetic weight at each transfer. Section 7 gives an alternative with equal integrated positive-frequency $\chi''$ at the matching temperature. Section 8 extends the existence argument to a dispersing square-lattice band. The models use a reduced, infinite-range Cooper interaction, with magnetic modes additional to the electrons. The transition refers to spontaneous pair order. There is no claim of a local Hubbard-model realization, a measured cuprate enhancement, or a calculation of phase stiffness.

### Relation to prior work

* [Scalapino, Rev. Mod. Phys. 84, 1383 (2012)](https://doi.org/10.1103/RevModPhys.84.1383), [preprint, Eqs. (17)–(18) and closing discussion](https://arxiv.org/abs/1207.4093), distinguishes the dressed bubble from the interaction and proposes moving magnetic weight in the normal state without suppressing that bubble. Here the projection is the static equal-time $d$-pair source with all fermion frequencies included. We impose equality as in [PC-2032](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2032).
* [Dahm and Scalapino, Phys. Rev. B 97, 184504 (2018)](https://doi.org/10.1103/PhysRevB.97.184504), [preprint, Figs. 3–4](https://arxiv.org/abs/1802.08007), calculate the sensitivity of a pairing eigenvalue to spin weight and discuss changes below the transition. Here a Hamiltonian parameter shifts the normal spectrum and one can bound both transitions directly.
* [Q. Qian, Physics Commons issue 3087](https://github.com/OpenRSI-Foundation/physics-commons/issues/3087), including the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/3087#issuecomment-7855883806), is a relevant earlier reduced-model attempt. We build on its collective-pair and magnetic two-level construction. Its sign change required switching the momentum matrix. For the role of momentum structure in spin-mediated attraction, see also [Scalapino, Loh and Hirsch (1986)](https://doi.org/10.1103/PhysRevB.34.8190). The key here is to make two contributions at the **same transfer** decay at different rates with frequency, and to arrange a crossing of the two *unadjusted* dressed bubbles.

## 1. Microscopic model

Let $Q=(\pi,\pi/2)$, with all momenta modulo $2\pi$. Start with two directed edges $k\to k+Q$. The two edges have the following coordinates and energies.

| edge | $\cos k_x$ | $\cos k_y$ | $\sin k_y$ | $`(\xi_k,\xi_{k+Q})`$ | $`(d_k,d_{k+Q})`$ |
|---|---|---|---|---|---|
| A | $(3\sqrt7-2)/12$ | $(\sqrt7+1)/4$ | $(\sqrt7-1)/4$ | $(5,5)$ | $(-10,-2)/24$ |
| B | $1/\sqrt2-\sqrt{962}/24$ | $1/\sqrt2$ | $1/\sqrt2$ | $(20,-20)$ | $(-\sqrt{962},\sqrt{962})/24$ |

Take $`0<k_x<\pi`$. Apply all eight square symmetries to each edge, keeping its energies. The four endpoint orbits are disjoint and each has size eight, as can be checked from the unordered pairs of cosines. Both families occur equally often at **each** member of the star $`\{\pm Q,\pm(\pi/2,\pi)\}`$. Each endpoint belongs to one edge. Use the fixed pair operator

```math
 A_0=8(104/24^2)=13/9,\qquad b_k=d_k/\sqrt{A_0},\qquad
 B=\sum_k b_k c_{-k\downarrow}c_{k\uparrow}.
```

It is singlet since $`b_{-k}=b_k`$, with square symmetry $B_{1g}$. The sums of $b_k^2$ on A and B are $1$ and $W=37/2$, respectively. Within one edge $i,j$, the factor $`2b_i b_j/(b_i^2+b_j^2)`$ is $\alpha=5/13$ on A and $-1$ on B.

In one block, for each of the two pairs $`\{q,-q\}`$ of transfers use two Pauli spins, with

```math
 M_q=(Z_{q1}+i Z_{q2})/\sqrt2,\qquad M_{-q}=M_q^\dagger,
 \qquad h_m=\frac{\Omega}{2}\sum_{\{q,-q\},a=1,2} X_{qa}.
```

Use one representative to define the two quadratures. The moments commute and $`M_q^\dagger M_q=1`$. Multiplying $M_q$ by any fourth root of unity or conjugating it is implemented by signed permutations of the two $Z$'s preserving $h_m$. Thus the moments transform as Fourier components under translations and square symmetries. With $`c_k\mapsto e^{ik\cdot a}c_k`$, take $`M_q\mapsto e^{iq\cdot a}M_q`$. Magnetic reversal sends $Z$ to $-Z$ and leaves $X$ invariant, implemented with $X$ and complex conjugation for each spin.

With $\sigma=+1,-1$ for up and down, set

```math
 h=h_e+h_m+gU,\quad h_e=\sum_{k,\sigma}\xi_k n_{k\sigma},\qquad
 U=\sum_{i\to j,\sigma}\sigma
 \left(M_{j-i} c^\dagger_{j\sigma}c_{i\sigma}
       +M_{i-j} c^\dagger_{i\sigma}c_{j\sigma}\right).
```

Here $i,j$ stand for momenta. There is **one** $M_q$ for all edges at $q$ in this block. Changing $\Omega$ cannot selectively change the coupling to either edge. The factor $\sigma$ makes this a longitudinal spin exchange.

Take $N$ copies, with

```math
 {\cal H}_N=\sum_{l=1}^N h_l-\frac{J}{N}
 \Big(\sum_l B_l\Big)^\dagger\Big(\sum_l B_l\Big),\qquad
 f_T(x)=\frac{\tanh(x/(2T))}{2x},\quad
 P(T)=f_T(5)+W f_T(20),\quad J^{-1}=P(1).
 \tag{2}
```

Use the continuous value at $x=0$. The copy index is a degeneracy in this first model. No restriction on the particle number is imposed, and the $\xi$'s include the chemical potential.

## 2. The transition criterion and the normal observables

The limiting grand potential per copy is the minimum over complex $\Delta$ of

```math
 {\cal F}(\Delta)=|\Delta|^2/J -
 T\log\mathrm{Tr}e^{-(h-\Delta B^\dagger-\bar\Delta B)/T}.
 \tag{3}
```

Here is a justification. The interblock terms are even in the fermions of each block, so an ordered tensor product gives the ordinary finite-dimensional mean-field problem. In the Gibbs variational principle symmetrize the state. Along convergent subsequences the fixed-size marginals tend to mixtures $`\int\rho^{\otimes k}\,d\mu(\rho)`$. For a brief proof, measure a linearly independent informationally complete positive operator basis summing to one on each block. Such a basis is obtained by taking $D^2-1$ small traceless Hermitian basis perturbations of $I/D^2$ and the complement in dimension $D$. Pass to a weak limit of the empirical outcome proportions. Sampling fixed $k$ without replacement differs from independent sampling by at most the probability of a repeated index, $O(k^2/N)$. Linear inversion gives the mixture formula with trace-one Hermitian matrices. These matrices are positive almost surely. Indeed one can test a positive one-block observable jointly with any nonnegative continuous function of the outcome proportions on $m$ other blocks. The resulting limit is nonnegative and as $m\to\infty$ independent sampling recovers that function at the mixing proportion. This forces each observable's inferred expectation to be nonnegative almost surely. A countable dense set of rank-one tests suffices.

The energy density tends to the mean of $\mathrm{Tr}\rho h-J|\mathrm{Tr}\rho B|^2$. Entropy subadditivity bounds the limiting entropy density above by the entropy of a limiting $k$-block marginal divided by $k$. Partition the mixing space into finitely many cells of diameter $\epsilon$. The entropy of mixing costs at most the log of the number of cells, and within each cell subadditivity gives at most $k$ times the entropy of the cell's average state. Let $k\to\infty$, then $\epsilon\to0$, using continuity of finite-dimensional entropy. This bounds the entropy density by $\int S(\rho)d\mu$. Product trials attain the resulting minimum. Completing the square in $\mathrm{Tr}\rho B$ and minimizing over $\rho$ gives (3). Nonzero minimizing amplitude means macroscopic pair order, since $\Delta=J\langle B\rangle$ in an extremal minimizer and the limiting squared average pair amplitude is the mixture of $|\langle B\rangle|^2$.

In the unique normal phase the limiting local state is the Gibbs state of $h$ and the block average $`N^{-1}\sum_l B_l`$ has vanishing mean square, also in reversed order. Local dynamics for finite real times reduces to that of $h$. To see this, write the Duhamel difference between full and isolated evolutions on a fixed local operator. The interaction commutator with its isolated evolution consists of bounded local factors times that average or its adjoint. Moving the average to the right costs $O(1/N)$ by evenness. The Gibbs mean-square norm therefore vanishes, and stationarity preserves this bound under the remaining full evolution. This works also for odd local fermion operators. Real-time spectral measures thus converge weakly. For the fermionic anticommutator measure the imaginary-time kernel $e^{-\tau\omega}/(1+e^{-\beta\omega})$ is bounded for $0\le\tau\le\beta=1/T$, giving convergence of the bubble as well. Distinct-block propagators vanish by block parity.

Write $\chi$ for the exact pair susceptibility **within** the normal block, before the collective term, and $\Pi$ for its disconnected two-line contraction. With $G$ the exact normal block Green function,

```math
 \chi=\int_0^\beta\langle B(\tau)B^\dagger\rangle_h\,d\tau,\qquad
 \Pi=\sum_k b_k^2 T\sum_n G_{k\uparrow}(i\omega_n)G_{-k\downarrow}(-i\omega_n),
 \quad \omega_n=(2n+1)\pi T. \tag{4}
```

Translation and spin conservation give diagonal propagators. Equivalently integrate the product of the two imaginary-time Green functions at equal $\tau$. Only $\Pi$ is the intrinsic susceptibility in the question. The radial derivative of (3) with respect to $|\Delta|^2$ at zero is $1/J-\chi$, by expanding the trace. Section 5 proves this criterion locates the upper thermodynamic transition.

## 3. What moves in frequency

At $g=0$ each magnetic line has imaginary-time correlation
$D_\Omega(\tau)=\cosh(\Omega(\beta/2-\tau))/\cosh(\beta\Omega/2)$
for $0\le\tau\le\beta$, by flipping an $X$ eigenstate. Its Matsubara transform at boson frequency $\nu$ is

```math
 D_\Omega(i\nu)=\frac{2\Omega\tanh(\beta\Omega/2)}{\nu^2+\Omega^2}.
 \tag{5}
```

For the **coupled** normal block, define $d\mu_q$ by placing mass
$`p_a|\langle b|M_q|a\rangle|^2`$ at $`E_b-E_a`$ for every pair of energy eigenstates, with Gibbs probabilities $p_a$. Fold the negative frequencies onto the positive half-line, counting zero once, to get $dF_q$. Its total mass is exactly one. By inversion and detailed balance, the positive-frequency dissipative spin spectrum in the convention $\chi_m''/\pi$ is $\tanh(\beta\omega/2)dF_q$ for $`\omega>0`$.

Let $\mathrm{ad}_h M=[h,M]$. Since $[U,M_q]=0$ and $`\mathrm{ad}_{h_m}^2 M_q=\Omega^2 M_q`$,

```math
 \int(\omega^2-\Omega^2)^2\,dF_q
 \le \|(\mathrm{ad}_h^2-\Omega^2)M_q\|^2
 =g^2\|[U,[h_m,M_q]]\|^2\le (128g\Omega)^2.
```

We used $`\|U\|\le64`$ by counting terms and $`\|[h_m,M_q]\|\le\Omega`$ from the two commuting quadratures. Thus the mass outside $`|\omega-\Omega|<1/4`$ is at most $(512g)^2$. Nearly the entire moment moves between disjoint low and high windows, at every transfer, in the normal phase. The positive $\chi_m''$ also loses low and gains high weight. Its unweighted integral in this example changes because of detailed balance. Section 7 removes even this difference if desired.

## 4. Two frequency dependences at a single momentum

All finite-block responses are even analytic near $g=0$, since flipping all $Z$'s changes $g$ to $-g$. Define $K_x=K(x,\Omega,T)$, with $`x>0`$, by

```math
 B_n(x)=(\omega_n^2+x^2)^{-1},\qquad
 K_x=T^2\sum_{n,m}D_\Omega(i\omega_n-i\omega_m) B_n(x)B_m(x)>0.
 \tag{6}
```

For a line whose initial and scattered electronic energies have equal absolute value $x$, use

```math
 \begin{split}
 C_x&= f_T(x)\frac{\tanh(\Omega/(2T))}{2T\Omega\cosh^2(x/(2T))},\\
 S_x&=K_x-C_x,\qquad O_x=S_x+x\partial_x K_x .
 \end{split} \tag{7}
```

The $g^2$ coefficients of $\Pi$ and of $\chi-\Pi$, respectively, are

```math
 S=S_5+W O_{20},\qquad V=-\alpha K_5+W K_{20}. \tag{8}
```

In particular $\Pi=P+g^2 S+O(g^4)$ and $\chi=P+g^2(S+V)+O(g^4)$.

**Derivation.** Expand the time-ordered exponential to two insertions of $U$ in the free block. Disconnected vacuum contractions cancel with trace normalization. A one-insertion closed electron loop vanishes (the edge is off diagonal). Both insertions on a single external line give the two one-line corrections already included in $\Pi$. An insertion on each line of a pair must take $i,-i$ to $j,-j$, since the two pair sources have zero momentum. The spins give $(+1)(-1)$, the two orders cancel the factorial and the moments give (5). The free up and down lines on each side multiply to $B_n$ and $B_m$. Thus a directed transition contributes $`-b_i b_j K_x`$, with the reverse also present. This yields $V$ after summing. Inversion images account for the other spin assignment, already present in the sum over $k$. The coefficient isolates the interaction joining the two lines, without a one-electron dressing contribution.

For clarity, the self-energy insertion in a free propagator $`G^0_i(n)=(i\omega_n-\xi_i)^{-1}`$ gives the coefficient
$`(G^0_i(n))^2 T\sum_m D_\Omega(i\omega_n-i\omega_m)G^0_j(m)`$
by contracting the intermediate electron and the two moments. Adding the correction on the time-reversed line, per unit $b_i^2$, gives

```math
 2T^2\sum_{n,m} D_\Omega(i\omega_n-i\omega_m)
 B_n(x)^2 B_m(x)\,(\xi_i\xi_j-\omega_n\omega_m).
 \tag{9}
```

This also follows directly by taking twice the real part of $`G^0_i(n)G^0_j(m)`$ times $B_n$. Changing $`\xi_i\xi_j`$ from $x^2$ to $-x^2$ changes (9) by $`x\partial_x K_x`$, using symmetry in $n,m$. The sums and differentiated sums converge absolutely.

To evaluate (9) at equal signs, it suffices to evaluate it on one orbital with a coupling $`gZ(n_\uparrow-n_\downarrow)`$ and magnetic Hamiltonian $\Omega X/2$. It has the same free lines and (5), and the spin trace kills the possible Hartree loop. In this auxiliary calculation the vertex coefficient is $-K_x$. The empty and doubly occupied states alone enter the pair numerator and see no magnetic perturbation. In the partition function the singly occupied states acquire a factor

```math
 \frac{\cosh(\beta\sqrt{\Omega^2/4+g^2})}{\cosh(\beta\Omega/2)}
 =1+g^2\frac{\beta\tanh(\beta\Omega/2)}{\Omega}+O(g^4).
```

Their unperturbed probability is $1/(2\cosh^2(\beta x/2))$, so the full pair coefficient is $-C_x$. Subtracting the vertex gives $S_x$, proving (7)–(8).

**Evaluation without a frequency cutoff.** Put $a=x/(2T), b=\Omega/(2T)$, $s(u)=\sinh(u)/u$ with $s(0)=1$. The inverse fermionic transform of $B_n$ on $`0<\tau<\beta`$ is
$\sinh(x(\beta/2-\tau))/(2x\cosh a)$, as direct integration verifies. Integrate its square times $D_\Omega(\tau)$ to obtain

```math
 K_x=\frac{[s(2a+b)+s(2a-b)]/2-s(b)}
              {8x^2 T\cosh^2 a\cosh b}. \tag{10}
```

For $`x\partial_x K_x`$, the derivative of the numerator under $x\partial_x$ is $`a[s'(2a+b)+s'(2a-b)]`$, and the logarithmic derivative of the denominator is $2+2a\tanh a$.

Here are values at $T=1$, multiplied by $10^6$ and rounded. All inequalities below use outward enclosures.

| $\Omega$ | $K_5$ | $W K_{20}$ | $S$ | $V$ | $S+V$ |
|---|---:|---:|---:|---:|---:|
| 1 | 1778.157 | 571.803 | 34.307 | −112.103 | −77.796 |
| 8 | 1065.563 | 481.852 | 18.201 | 72.020 | 90.221 |

Both positive kernels decrease as the magnetic frequency goes up. The same-sign penalty loses about 40% and the opposite-sign benefit loses about 16%. Their balance reverses. One can see why from the time integral. The larger electronic energy concentrates the squared propagator near the ends of the time interval, where increasing $\Omega$ has less effect on $D_\Omega$. Even $`S_H-S_L`$ at $T=1$ is **negative**. The improvement there comes from the vertex overcoming that loss.

## 5. Explicit control of the transition

Write $r=|\Delta|,\ y=r^2,\ D=\partial_y{\cal F}$, using real $\Delta=r$ by charge symmetry. Diagonalizing the independent free pair sectors gives at $g=0$

```math
 D_0(y,T)=J^{-1}-\sum_k b_k^2 f_T(E_k),\qquad
 E_k=\sqrt{\xi_k^2+b_k^2 y}.
 \tag{11}
```

Indeed each $(k\uparrow,-k\downarrow)$ sector has two single states of energy $\xi_k$ and two mixed even states of energies $`\xi_k\pm E_k`$. In particular $D_0(0,T)=P(1)-P(T)$.

We give the quantitative details to certify an actual positive range of $g$. The same bounds cover Section 7. We have $`\sum b_k^2=19.5,\ \max b_k^2<2,\ \|B\|<25`$ by Cauchy–Schwarz, $`\|h_e+h_m\|\le1300`$, and $`\|U\|\le64`$.

**Trace bounds.** Use $R=512,\ z=(Rg)^2$. For real $T\ge0.99$ and any real $r$, vary $r$ and $g$ in complex disks of radii $1/R$ about $r,0$ (continue the real source as $`r(B^\dagger+B)`$). The dimensionless exponent perturbation has norm $`d\le114/(RT)<0.23`$. The partition function divided by its unperturbed value differs from one by at most $e^d-1$. In fact the exponential expansion with ordered insertions has simplex volume $1/j!$ at order $j$, and trace Hölder bounds each integrand by the unperturbed trace times $d^j$. For the positive exponential factors with time fractions $t_i$ one uses Schatten exponents $1/t_i$, and operator norms for insertions. This proof also applies to fixed imaginary-time insertions of norm at most one.

The analytic function obtained by multiplying the log of this trace ratio by $-T$ has modulus at most 2 on these disks. For example $`T[-\log(2-e^d)]\le 2Td<2`$ for $d\le0.23$. At $r=0,\ 0.99\le T\le2$ one may also vary $T$ by a complex $10^{-4}$ about the real center. Then
$`d\le114/(R\cdot0.9899)+1300\cdot10^{-4}/(0.9899\cdot0.99)<0.37`$.
Use the trace ratio to the fixed real center, and $`(2.0001)[-\log(2-e^{0.37})]<2`$. Terms independent of $g$ drop out of all perturbation estimates. At fixed real $T$, the normalized imaginary-time one-particle functions have modulus at most $`e^{0.23}/(2-e^{0.23})<2`$. Thus $`|\Pi|<100`$ on the $g$-disk by (4).

**Derivative and Taylor bounds.** Cauchy estimates in these disks, summed over positive even powers of $g$, imply

```math
\begin{split}
 |D-D_0|&\le 2R^2 z/(1-z)<10^{-12},\\
 |\partial_y(D-D_0)|&\le 4R^4 z/(1-z)<10^{-7},\\
 |\partial_T(D-D_0)(0,T)|&\le 2R^2\,10^4 z/(1-z)<10^{-8}
       \quad (0.99\le T\le2).
\end{split} \tag{12}
```

For the first two inequalities an even perturbation $F(r)$ has $|\partial_y F|\le\sup |F''|/2$ and $|\partial_y^2 F|\le\sup |F^{(4)}|/12$ along $0\le u\le r$. For the latter use $rF''-F'=\int_0^r u F'''(u)du$ and $F'''(0)=0$. The bounds include $r=0$. Keeping only powers $g^4$ and higher, the absolute errors **after division by $g^2$** in the quadratic expansions of $\chi,\Pi$ are bounded respectively by

```math
 2R^6 g^2/(1-z)<4\cdot10^{-8},\qquad
 100 R^4 g^2/(1-z)<10^{-10}. \tag{13}
```

**Global minimum.** For $r\ge50$, $`D\ge J^{-1}-25/r>0`$ directly from the derivative of the trace. For $T\ge2$, $`D_0(y,T)\ge P(1)-P(2)>0.01`$ and (12) applies. In the remaining region $0.99\le T\le2,\ r\le50$, $`5\le E_k<80`$, $`u_k=E_k/(2T)\ge1.25`$, and

```math
 \partial_y D_0=\sum_k b_k^4
 \frac{\tanh u_k-u_k\,\mathrm{sech}^2u_k}{4E_k^3}>2\cdot10^{-6}.
```

The numerator increases from a value greater than $0.49$ at $1.25$ and $`\sum b_k^4\ge19.5^2/32>10`$. Moreover $`D_0(0,0.99)<-0.00005`$, and

```math
 -P'(T)=\frac{\mathrm{sech}^2(5/(2T))+W\,\mathrm{sech}^2(20/(2T))}{4T^2}
 >0.001\qquad(0.99\le T\le 2).
```

Thus $D(0,T)$ has one zero in this interval, the normal minimum is unique above it, and a nonzero amplitude emerges continuously just below it. This rules out an earlier discontinuous onset.

By (12) the zero lies within $10^{-6}$ of 1. There $`0.006646<\partial_T D(0,T)<0.006650`$. The mean value theorem and (13) give

```math
 \frac{T_{c,\Omega}-1}{g^2}
 =\frac{S(\Omega,1)+V(\Omega,1)+e_\Omega}
 {\partial_T D(0,\widetilde T_\Omega)},\qquad |e_\Omega|<4\cdot10^{-8}.
```

This proves (1). In the limit the denominators are $-P'(1)$, giving the separate leading coefficients $-0.011702032\ldots,\ 0.013570886\ldots$. Analyticity at the simple zero gives the stated quartic remainder.

## 6. Exact matching at a common normal temperature

Equations (7)–(10) give opposite signs at the ends of the comparison interval.

| $T$ | enclosure of $`10^6(S_L-S_H)`$ |
|---|---:|
| 1.005 | $[8.389396,8.389397]$ |
| 1.020 | $[-14.748382,-14.748381]$ |

By (13) the error for $`10^6(\Pi_L-\Pi_H)/g^2`$ relative to this coefficient is less than $0.0002$. Continuity gives the asserted exact equality for each fixed $g$. There is no temperature-dependent parameter in the Hamiltonians. The matching temperature can depend on $g$. The two bubbles need not coincide at other temperatures.

Throughout this interval $`10^6 V_L<-90`$ and $`10^6 V_H>60`$ by interval evaluation. Thus (13) proves $`\chi_L(T_*)<\Pi_L(T_*)=\Pi_H(T_*)<\chi_H(T_*)`$. In particular the interaction effect at matching has the same sign reversal as the full transition changes relative to $g=0$.

## 7. Alternative with equal area under the positive $\chi_m''$

For this version add to each $`\{q,-q\}`$ a binary variable $n_q=0,1$, common to its two quadratures. Add $\eta\Omega n_q$ to $h_m$ and replace $M_{\pm q}$ by $`n_q M_{\pm q}`$ everywhere. This is an equilibrium magnetic occupation with two sectors. For a chosen pair of models, $\eta$ is fixed on both sides, so again only the overall magnetic energy scale $\Omega$ changes. We prove that a common $\eta\in(0.10,0.25)$ and $`T_*\in(1.005,1.020)`$ exist for every $g$ in (1). The conserved spectral quantity here is the positive dissipative area instead of the equal-time sum.

At $g=0$, define $p_\Omega=(1+e^{\eta\Omega/T})^{-1}$. Equation (5) gets the factor $p_\Omega$. Since at second order only one magnetic contraction occurs, (8) becomes $`p_\Omega S,p_\Omega V`$. Bounds (12)–(13) still hold. In particular $`p_\Omega(\eta,1)>0.11`$, so the strict inequalities $`T_{c,L}<1<T_{c,H}`$ and the normal vertex signs persist. For this variant the leading transition coefficients from Section 5 are multiplied by the respective $p_\Omega(\eta,1)$.

Write $`A_\Omega=\int_{0^+}^\infty\chi_m''(q,\omega)d\omega/\pi`$, independent of the chosen star member. It is continuous even at energy crossings, since the folded test function $\tanh(\beta|\omega|/2)$ is continuous and vanishes at zero. Equivalently one can use continuous functional calculus for the finite-dimensional commutator on matrices. Now the folded total mass is $\langle n_q\rangle\le1$, and Section 3's moment bound is unchanged. By Cauchy–Schwarz, the first absolute moment about $\Omega$ is at most $128g$. The derivative of the test function on the folded axis is at most $1/(2T)$. Also the trace argument of Section 5 for the insertion $n_q$ gives $`|\langle n_q\rangle-p_\Omega|\le2z/(1-z)`$. In the matching rectangle this gives

```math
 |A_\Omega-p_\Omega\tanh(\Omega/(2T))|<10^{-9}.
```

The following sign margins hold on entire opposite faces of the rectangle. The first two rows use (13) to pass from the displayed coefficient to the exact bubble difference. The last two use the area bound.

| Face | quantity at $g=0$ or leading coefficient | bound |
|---|---|---:|
| $T=1.005$ | $`10^6(p_L S_L-p_H S_H)`$ | $`>5`$ |
| $T=1.020$ | same | $`<-6`$ |
| $\eta=0.10$ | $`p_L\tanh(L/(2T))-p_H\tanh(H/(2T))`$ | $`<-0.07`$ |
| $\eta=0.25$ | same | $`>0.06`$ |

To see simultaneous matching, add the continuous vector $`((\Pi_L-\Pi_H)/g^2,A_H-A_L)`$ to $(T,\eta)$ and clamp both coordinates to the rectangle. By Brouwer's fixed point theorem the map has a fixed point. Strict inward signs exclude all boundary points, so both components of the vector vanish there. Thus **both** the intrinsic bubble and the positive magnetic area agree exactly. The leakage estimate of Section 3 bounds the dissipative area outside each corresponding window by $(512g)^2$, since the test function is at most one. The common area exceeds $0.1$ since $`p_H>0.11`$ and $`\tanh(H/(2T))>0.99`$ there. This gives an equal-area transfer at fixed momentum, including the response of the moments to the electrons.

## 8. Dispersing-band extension (existence, without the numerical gain bound)

The degeneracy in (2) is convenient for a quantitative witness. The sign reversal and exact crossing also survive with distinct momenta in a two-dimensional band. We specify the nonlocality involved.

Take a periodic square momentum grid of side divisible by four, increasing to the Brillouin torus. Group momenta into orbits under the square group and addition of the star of $Q$. The additions are contained in $(\pi/2)\mathbb Z^2$ modulo $2\pi$, so an orbit has at most 128 points and contains $-k$ for every $k$. Give each orbit independent magnetic quadratures as in Section 1. This uses many internal magnetic flavors with the same momentum star. Let $B_l$ sum $`d_k c_{-k\downarrow}c_{k\uparrow}`$ over orbit $l$, and divide the collective interaction by the **total number of momenta**. Sum the individual Hamiltonians and the pair operators over orbits, once per orbit. Choose $J^{-1}$ once as the resulting free bubble per momentum at 1.

Choose a smooth square-symmetric dispersion equal to the table energies on small disks about the 32 endpoints, by using disjoint smooth cutoff functions equal to one there. Outside slightly larger disks one can use $`-2t(\cos k_x+\cos k_y)`$ with $`t>0`$, leaving a bare Fermi line crossing the diagonals. Take all disks sufficiently small to miss $(\pi/2,\pi/2)$ and its images. For each original directed edge $i\to j$ apply the same real smooth exchange envelope $m(u/\epsilon)$ to $i+u\to j+u$ within the disks. Here $m$ is a fixed nonzero radial bump supported on the unit disk and $\epsilon$ is the common radius. Include the Hermitian reverse as in Section 1. Every such transfer belongs to the same star. Unused momenta still enter the pairing source and the dressed bubble.

For precision about the thermodynamic limit, each orbit is a bounded finite block with parameters in a compact set. Empirical sums of continuous block trace functions per momentum converge by ordinary momentum Riemann sums, counting a function of a block at each member divided by its orbit size. Exceptional smaller orbits are confined to the fixed sets of finitely many nonidentity affine symmetries, of zero area. Generic orbits can be labelled in lexicographic order, discontinuous at most on finitely many seams. Formula (3) becomes the same quadratic term plus the limiting sum of trace terms per momentum. To justify it, round the block matrices, including their pair operators, to finitely many types at uniform operator error $\delta$, with type boundaries of zero limiting measure. The many-body energy error per momentum is $O(\delta)$ by bounded block size and the product difference bound on the collective term. For finitely many types apply the empirical measurement argument in Section 2 to each type jointly, obtaining a mixture of products with one density matrix per type. Types of vanishing fraction drop out. Entropy subadditivity across types and the previous conditional entropy bound give the corresponding variational formula, with a single common $\Delta$ on completing the square. Take $\delta\to0$ on a bounded disk containing the minimizers, which exists by the uniform linear source bound.

In a unique normal minimum the squared average pair amplitude again vanishes. Indeed the rounded Gibbs variational bound applied to the original states gives mixtures within $O(\delta)$ of the rounded minimum. Completing the square at their own mean fields bounds the excess below by the excess of the rounded potential there. Uniform convergence and uniqueness force concentration at zero as $\delta\to0$. The same argument shows that the mean trace distance of the one-block marginals from the isolated Gibbs states tends to zero. In detail, the remaining excess is the mean of the nonnegative one-block Gibbs variational gaps at those fields. Uniform compactness and uniqueness of the finite-block Gibbs state give a positive minimum gap for any fixed positive trace distance. For this assertion about individual block marginals, the rounding may also group by a finite $\delta$-net of their density matrices before symmetrization, passing to a subsequence for type frequencies. This preserves the original type-average states and makes the original individual states within $2\delta$ of their type averages. The zero-field dynamics argument of Section 2 then applies in block average, with uniform commutator bounds. For each $`0<\tau<\beta`$ the fermionic kernel of Section 2 is smooth with exponential tails, so it has an integrable Fourier transform. Integrating the real-time bound gives convergence in mean absolute error of the imaginary-time propagators. Uniform boundedness then gives convergence of their products and of the averaged bubble.

At $g=0$ the free radial derivative is the momentum average version of (11), with $`b_k=d_k`$. It is strictly increasing in $y$, has strictly positive $T$-derivative at $y=0,T=1$, and vanishes there. The $E=0$ limits follow by Taylor expansion. Bounded block sizes give uniform analytic perturbations on compact positive-temperature intervals and uniform $O(1/T)$ trace contributions to the radial derivative at high $T$ by the second source derivative bound. Together with the large- $r$ bound this preserves the continuous upper transition for sufficiently small $g$.

In the two-insertion calculation only a return along the same edge or the inversion partner on the other pair line contributes. Consequently each of $S,V$ per momentum is, to leading order in $\epsilon$, the corresponding entry in (8) times

```math
 A_0\,\epsilon^2\int_{\mathbb R^2} m(v)^2\,d^2v/(2\pi)^2 .
```

The error is $o(\epsilon^2)$ uniformly for $1\le T\le1.020$, by continuity of the form factors and the fixed finite-block trace derivatives. The rest of the band contributes only to the common free bubble at this order. Thus choose $`\epsilon>0`$ small and fixed, then $`g>0`$ sufficiently small. All strict signs for the two transition shifts and the two faces of the bubble crossing persist, proving exact matching by continuity. One can additionally allow weak magnetic scattering at the Fermi line by adding a sufficiently small, fixed square-symmetric exchange amplitude on the remaining star edges. The strict coefficient inequalities are open under such a perturbation by bounded block size. This extension uses momentum-selective coupling and independent magnetic modes per orbit. It does not establish the effect for a short-range one-band spin Hamiltonian.

## 9. Reproduction and limits of the certificate

Run `python3 verify_all.py` with standard Python 3. The verifier uses integer endpoints in units of $10^{-54}$, with outward rounding at every operation. It evaluates exponentials on endpoints after division by 64, summing through order 44 and bounding the tail by twice the next term, then squaring six times. It checks geometry, the analytic bound constants, (10) and its derivative, transition enclosures, both matching arguments, and the vertex signs on 30 subintervals. The negative control sets $\alpha=1$, thereby making the same-sign contribution too large for reversal, and requires the sign test to fail. Optimized Python is rejected.

The verifier certifies the arithmetic inequalities of the finite-block proofs. The thermodynamic limit, identities from the thermal expansion, continuity arguments and dispersing-band extension are analytic arguments given above. The proof uses infinite frequency sums and establishes exact matching by continuity and strict sign changes.

### Independent sum check

The script also checks the signs at $T=1,1.005,1.020$ directly from (6) and (9), separately from the closed forms. It brackets $\pi$ by the alternating series in $16\arctan(1/5)-4\arctan(1/239)$. For even $N=192$ keep $`|n+1/2|,|m+1/2|<N`$. Here are details of the rigorous tail terms in the script.

Write $A=6N,\ f=1/(2x)$. For $T\ge1$, by the midpoint integral bound for convex powers,

```math
 U_p(j)=T\sum_{|n+1/2|\ge j}|\omega_n|^{-p}
 \le (6j)^{1-p}/(3(p-1)),\qquad p>1
```

for positive integer $j$. Also $`T\sum_m D_\Omega(i\omega_n-i\omega_m)=1`$ by (5) in the time domain at zero, and $`T\sum_n B_n(x)=f_T(x)\le f`$. In absolute value (9) is bounded termwise by $`2D_\Omega B_n^{3/2} B_m^{1/2}`$ with the common $T^2$ understood, by Cauchy–Schwarz on the two energy-frequency vectors.

On the omitted part where both absolute half-indices are at least $N/2$, bound $B_m^{1/2}\le2/A$, then sum the magnetic line over $m$. For the remaining omitted pairs the smaller frequency magnitude is less than half the larger, so $`D_\Omega\le 8\Omega/\max(|\omega_n|,|\omega_m|)^2`$. For (6) use $8\Omega/A^2$. For (9), when $m$ is the large index combine the denominator with $B_m^{1/2}$ and use $`T\sum_n B_n^{3/2}\le f/x`$. When $n$ is the large index use $`B_m^{1/2}/\omega_n^2\le(1+x^2/A^2)B_m^{3/2}`$. This gives, respectively, a nonnegative tail for (6) and an absolute tail for (9) bounded by

```math
 \frac{4U_2(N/2)}{A^2}+\frac{8\Omega f^2}{A^2},
 \qquad
 \frac{4U_3(N/2)}{A}+16\Omega(2+x^2/A^2)U_3(N) f/x.
```

The direct enclosures include the closed-form intervals and suffice by themselves for the coefficient signs and the crossing bracket.
