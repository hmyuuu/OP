# Local flux quanta in the projected kagome Dirac state

## Result and scope

**Yes, coherent local fluctuations can lower the energy on large periodic clusters.** There is a particularly small trial space for which the sign can be proved. On each of the 48-, 108- and 192-site tori below it suffices to mix the Dirac wave function with **one** projected Slater determinant obtained by switching on a localized pair of opposite flux quanta for one unit of auxiliary imaginary time. Only six hopping phases change. The mixing coefficient can be real. The proof works at every positive algebraic duration and also for a translation sum of the pair. If successive switches are allowed, the complex span contains every spin singlet, though representing them this way may be expensive. It does not require optimizing a Lanczos parameter on top of the trial states.

There are two distinct comparisons here.

* The rigorous large-torus statement concerns a time-dependent auxiliary field. The final orbitals have undergone a specified finite amount of free-fermion evolution. The proof gives a strict sign, with no claim of a useful lower bound on the magnitude for that one determinant.
* For an independently diagonalized, **static** pair field I also calculate the projected energy of the pair alone and the two-state variational minimum. On 12 and 18 sites the signs are certified by complete spin sums. On 48 sites the calculation is statistical. In each calculation the isolated static pair costs energy and coherent mixing gives a gain. The large-torus proof does not pass to infinite auxiliary time by continuity.

All energies and shifts below are **total** in units of positive exchange $J$, except where explicitly divided by $N$. There is no extrapolation to a nonzero gain per site, claim of monopole proliferation or identification of the true phase.

## 1. Tori, hopping and charge

Let $N=3wh,\ m=N/2$. Take coordinates modulo $w,h$, with even $w$ and $w,h\ge2$. In a triangular Bravais basis at 60 degrees the sites $A,B,C$ have offsets $(0,0),(1/2,0),(0,1/2)$. Number them from zero by $3(x+wy)+a$, with $a=0,1,2$. Use the counterclockwise triangles

```math
 (A_{xy},B_{xy},C_{xy}),\qquad
 (A_{xy},B_{x-1,y},C_{x,y-1}).
```

Their edges give the periodic spin bonds, each once. Set $`H=\sum_e {\bf S}_i\cdot{\bf S}_j`$. Each triangle has bond sum $+3/4$ or $-3/4$ by adding its three spins. Hence $-N/2\le H\le N/2$.

For the real one-particle hopping $h_0$, use $+1$ on the first triangle and $1,s,s$ in cyclic order on the second, with $`s=(-1)^{x+[y=0]}`$. This includes an antiperiodic seam in $y$ for the fermions. The counterclockwise hexagon at $x,y$ is

```math
 (B_{xy},A_{x+1,y},C_{x+1,y},B_{x,y+1},A_{x,y+1},C_{xy}).
```

The triangular products equal 1 and the hexagonal products equal $-1$ since adjacent columns give opposite signs. The Hamiltonian for hopping matrix $h$ is $`K(h)=\sum_{ij\sigma}h_{ij}c^\dagger_{i\sigma}c_{j\sigma}`$. Products of entries in the indicated cyclic order define our flux convention. Reversing the convention interchanges the charges.

Write $`K_0=K(h_0)`$. Fill its lowest $m$ spatial orbitals twice, once per spin, giving a real determinant $\Phi$ with energy $\epsilon_0$. Use a closed shell, verified below. Let $P$ keep just one particle per site and put $D=P\Phi$. In a spin configuration with up sites $I$, its amplitude, up to a common sign, is

```math
 (-1)^{\sum_{i\in I} i}\det U_I\det U_{I^c},
 \tag{1}
```

where $U$ contains the occupied columns in site coordinates and both row sets are sorted. The sign is from shuffling the creation operators into site order. The same formula applies to complex and non-orthonormal columns. These determinants are spin singlets before and after projection.

### Localized pair

Choose a hexagon $p$ and a second $q=p+(w/2,\lfloor h/2\rfloor)$. Count the six directed edges of each hexagon from zero in the displayed order. On edges $1,3,5$ of $p$ multiply the hopping by $e^{ia_j}$ and on edges $0,2,4$ of $q$ by $e^{-ib_j}$, with conjugates on reverse links. Keep the moduli and all other hoppings unchanged. Take $`0<a_j,b_j<\pi`$ and each triple sum in $(\pi,2\pi)$. Call the new matrix $h_p$.

Use the compact **relative** flux on each face, the principal argument of the ratio of its Wilson product to the Dirac product. The division is important on a background of $\pi$ hexagons. Each core consists of a hexagon and three adjacent triangles. For $`A_*=\sum a_j`$ the first core has relative fluxes

```math
 (A_*-2\pi,\ -a_1,\ -a_2,\ -a_3).
```

The second has $`(2\pi-\sum b_j,b_1,b_2,b_3)`$. All other relative fluxes vanish. The two triples of triangles have opposite orientations (up versus down) and cannot overlap. Thus the charges in flux units are precisely $-1,+1$, with no change to the total. For the static calculation $`a_j=b_j=\pi/2`$, giving four equal contributions per core. The Wilson products of the individual faces are nontrivial. Simply adding $2\pi$ to a single plaquette would be invisible.

There is also a spacetime definition. In temporal gauge take one time step from the bare links to the modified links. For a prism over a face sum the top relative principal angle minus the bottom one and subtract the oriented sum of principal link changes around the face (the side contributions). The result is $-2\pi$ at $p$, $+2\pi$ at $q$, zero elsewhere. This gives compact lattice monopole events at the switch. The time slice with the flux is held up to the final projection. This fixes how the two hopping fields are compared. A time-dependent gauge transformation must transform the temporal links as well. The static use of “pair” refers to the resulting flux profile. The two charges do not define separate conserved sectors of the projected spin Hilbert space.

## 2. A strict variational inequality at finite duration

Take $w=h=L$ even, $L\ge4$. With $`t>0`$ define

```math
 M_p(t)=P\exp[-t(K(h_p)-\epsilon_0)]\Phi,\qquad
 \Psi=D+\lambda M_p(t).
 \tag{2}
```

This is directly constructible using (1) with columns $e^{-t h_p}U$ and overall factor $e^{t\epsilon_0}$, by commuting the quadratic evolution through the creators. In the absence of the switch (2) gives $M_p=D$ at every $t$. The evolution uses only auxiliary hopping, with no intermediate projection and no spin Hamiltonian in the ansatz.

**Theorem.** Suppose $D\ne0$ and $HD$ is not proportional to $D$. Set

```math
 (a_1,a_2,a_3)=(6,9,10)\theta,\quad
 (b_1,b_2,b_3)=(7,8,11)\theta,\quad
 \theta=2\arctan(2^{1/d}/10),
 \tag{3}
```

where $d$ is any prime greater than $\max(44,N)$. For any $p$ and **every positive algebraic $t$**, some real $\lambda$ gives $`E(\Psi)<E(D)`$, where $E$ denotes the Rayleigh quotient. One may instead use the sum of (2)'s pair determinants over all $p$, or their real parts. The hypotheses hold for $L=4,6,8$, with $d=53,109,193$, respectively.

The slightly unequal angles in (3) make the proof possible. They satisfy $`0.19<\theta<0.22`$ by $`1<2^{1/d}<1.1`$ and $u-u^3/3\le\arctan u\le u$ here. Thus both $25\theta$ and $26\theta$ lie strictly between $\pi$ and $2\pi$.

### Proof

Put $E=E(D),\ R=(H-E)D$. A sufficient condition is

```math
 f_p(t,\theta)=\mathrm{Re}\langle R,M_p(t)\rangle\ne0,
```

since the energy difference has numerator $`2\lambda f_p+\lambda^2\langle M_p,(H-E)M_p\rangle`$ over $`\|\Psi\|^2`$. For example, take $`\lambda=-f_p/(N\|M_p\|^2)`$. The numerator is at most $`-f_p^2/(N\|M_p\|^2)`$ since $`\|H-E\|\le N`$. This works even when the pair alone costs energy.

All $f_p$ agree. Translation in $x$ accompanied by site signs $(-1)^y$, and translation in $y$ accompanied by signs $`(-1)^{[y=L-1]}`$, preserve $h_0$ and carry the switched links to their translates. This follows on the two triangle types above. The second quantized operations preserve $\Phi$ up to phase by the closed shell. They commute with projection and act on projected states as ordinary translations times a constant sign from the gauge and fermion permutation. They therefore commute there with $H$, and the phases in the inner product cancel.

First let $\theta$ vary. Write $z=e^{i\theta}$ and $`\Delta_p=K(h_p)-K_0`$. For a changed directed edge $e=(i,j)$ let $`T_e=(h_0)_{ij}\sum_\sigma c^\dagger_{i\sigma}c_{j\sigma}`$. Its two terms in $\Delta_p$ are

```math
 (z^{k_e}-1)T_e+(z^{-k_e}-1)T_e^\dagger,\qquad
 (k_e)=(6,9,10,-7,-8,-11).
```

Differentiating gives

```math
 M_p''(0)=P\left([K_0,\Delta_p]+\Delta_p^2\right)\Phi.
 \tag{4}
```

Apply to Laurent polynomials the real, inversion-symmetric linear functional

```math
 \mathcal L(z^k)=
 \begin{cases}
 1 & k=0,\\
 0 & 6\le |k|\le11,\\
 -1 & \text{otherwise}.
 \end{cases}
```

It sends each single change $z^{\pm k_e}-1$ to $-1$. Products from distinct edges go to zero, since the absolute frequencies of the sums or differences are in $1,\ldots,5$ or at least 12. Opposite hops on the same edge give 2. A double hop in the same direction cannot end singly occupied. Each bond is changed exactly once as $p$ ranges over all cells, by the complementary choices of edge parity. Thus the commutators sum after applying $\mathcal L$ to $`[K_0,-K_0]=0`$.

The operator $`\{T_e,T_e^\dagger\}`$ preserves both site occupations. Restricted to one fermion per site it is $`1-4{\bf S}_i\cdot{\bf S}_j`$. Indeed the triplets cannot hop into a doublon by spin conservation and on a singlet each direction has squared hopping norm 2. Hence (4) yields the vector identity

```math
 \mathcal L\sum_p M_p''(0)=(4N-8H)D.
 \tag{5}
```

Taking the real pairing with $R$ gives $`-8\|R\|^2`$. The functional commutes with real parts on the unit circle since its values are real and invariant under frequency reversal. In particular for every $p$ the real trigonometric polynomial $`\partial_t^2 f_p(0,\theta)`$ is nonzero as a polynomial of degree at most 22. This already proves the result for generic angles and sufficiently short times.

To fix the parameters exactly, let $F$ be the splitting field of the characteristic polynomial of $h_0$ over the rationals with $i$ adjoined. The degree divides $2N!$ since the distinct roots are permuted. Real occupied vectors can be taken over the real part of this field by solving linear systems, without orthonormalizing. This only changes the scale of $\Phi$. All Laurent coefficients in the last scalar polynomial then lie in $F$, also after taking the real part since conjugation sends $z$ to $z^{-1}$. After multiplying by $z^{22}$ the degree is at most 44. But $2^{1/d}$ has degree $d$ by Eisenstein at 2. Its degree over $F$ is still $d$ by the tower law since $d$ is prime to $[F:\mathbb Q]$. The same holds for $z=(1+i2^{1/d}/10)/(1-i2^{1/d}/10)$ by inversion of this fraction. Thus the second derivative cannot vanish at (3).

Finally at these fixed phases the finite Hermitian matrix $`K(h_p)-\epsilon_0`$ has real algebraic eigenvalues and algebraic spectral projections (use Lagrange interpolation on distinct eigenvalues). Consequently $f_p(t,\theta)$ is a sum of real exponentials $e^{-\nu t}$ with algebraic coefficients. After gathering equal exponents at least one coefficient is nonzero by the derivative just proved. For algebraic $`t>0`$ the exponents are distinct algebraic numbers, so the sum cannot vanish by the elementary exponential independence argument in Appendix A. This proves the theorem. The strict inequality persists on an open neighborhood of the prescribed phases and time by continuity. For the fixed profile, at most finitely many real durations can be exceptions. A nontrivial sum of $k$ real exponentials with distinct exponents has at most $k-1$ real zeros, by induction using Rolle’s theorem after dividing by its first exponential.

### What the larger span achieves

Allow all translates, durations and $\theta$ in the open charge interval about (3), together with $D$. The linear span contains $HD$ by (5). Indeed the span is closed in finite dimension, so contains one-sided derivatives at zero. Evaluations on any arc span the dual of the Laurent polynomials of degree at most 22 by ordinary interpolation at 45 distinct points. Thus (5) uses only a linear combination of allowed vectors. Equivalently use the real parts and the even functional. This embeds the entire one-step Lanczos space. The proof for **one** determinant above is stronger in a different respect, since that two-vector space need not contain $HD$.

Let $`v=\|R\|^2/\|D\|^2`$. In the orthonormal basis proportional to $D,R$, the shifted spin matrix has diagonal $0,b$ and off-diagonal $\sqrt v$, with $b\le N$. Thus the gain in the larger span is at least $(\sqrt{N^2+4v}-N)/2$. A certified lower bound $`0<v_0\le v`$, $v_0\le1$, gives a gain at least $v_0/(N+1)$. These bounds are intentionally conservative. They are for the larger span only.

### A finite prescription without computing transition amplitudes

The span argument also yields a prescribed improving combination using at most $90L^2$ pair determinants and $D$. This makes explicit how many states suffice to approximate the derivative construction. Severe numerical cancellation may make this construction impractical for sampling.

Take $\theta_j=2\arctan((1000+j)/10000)$ for $`0\le j<45`$, all in the same charge interval, and set $`z_j=e^{i\theta_j}`$. Solve the nonsingular Laurent interpolation system $`\sum_j c_j z_j^k=\mathcal L(z^k)`$ for $-22\le k\le22$. Conjugating and reversing $k$ shows the weights are real. Set $`W_*=\sum_j |c_j|`$. For $`\|\Phi\|=1`$ form

```math
 B(t)=\frac12 D+
 \frac{1}{8Nt^2}\sum_{p,j}c_j
 \left[M_p(2t,\theta_j)-2M_p(t,\theta_j)+D\right].
```

By (5) its limit is $B(0)=(1-H/N)D$. For spin spectral averages in normalized $D$, the gain of this limit is

```math
 \frac{2v/N-\langle(H-E)^2(H+E)\rangle_D/N^2}
 {\langle(1-H/N)^2\rangle_D}\ \ge\ \frac{4v}{9N},
```

by the spin spectral bounds. Also $`\|B(0)\|\ge\|D\|/2`$.

For an explicit duration let $`u_1\le\|D\|`$ and $v_0\le v$ be the positive certified floors of Section 3. Choose any $`0<t\le1/(16N)`$ satisfying

```math
 \frac{5L^2 W_* (8N)^3t}{8N}\ \le\ \frac{v_0 u_1}{18N^2}.
```

This is always possible. In the $N$-fermion sector $`\|K(h_p)-\epsilon_0\|\le8N`$ by the one-particle absolute row sums. The third-order remainders of the exponentials after truncation at order two, combined in the second difference and divided by $t^2$, have norm at most $(10/6)e^{16Nt}(8N)^3t$. Hence the displayed left side bounds $`\|B(t)-B(0)\|`$. Passing to unit vectors costs at most a factor $4/u_1$ and taking energy differences at most another $N$. This leaves a strict gain of at least $2v_0/(9N)$ at finite duration, using only the prescribed coefficients. The tiny guaranteed duration and gain should not be read as physical estimates.

### Repeated switches

There is an exact extension if several switch intervals are allowed in succession. For $D\ne0$ the complex linear span of these histories **equals the entire spin-singlet space**. This is a statement about representability. It can require exponentially many determinants. The sign result for one switch above is independent of this extension.

Use products of the evolutions in (2) on $\Phi$, with a single $P$ at the end. Each interval can have its own translate, duration and angle in the permitted open interval of the one-parameter profile. Between pulses one can return to the bare field for a positive duration and then take the limit as this duration goes to zero. All vectors lie in finite dimension. Taking a first derivative in every duration at zero therefore puts

```math
 P (K(h_{p_s})-\epsilon_0)\cdots (K(h_{p_1})-\epsilon_0)\Phi
```

in the span, up to a sign. Equivalently use successive forward differences and closure. In each variable separately, extracting a nonzero Fourier frequency is a linear combination of values on the permitted arc by interpolation. Since the twelve signed frequencies in one interval are all distinct, this extracts **either directed hop on any desired bond** by selecting its translate. Consequently every ordered word in the $`T_e,T_e^\dagger`$, applied before projection, is available.

Use two successive factors to form $`\{T_e,T_e^\dagger\}`$. This block commutes with projection and acts on singly occupied states as $2(1-\Pi_e)$, where $`\Pi_e=2{\bf S}_i\cdot{\bf S}_j+1/2`$ exchanges the two spins. Hence all products of nearest-neighbour exchanges acting on $D$ belong to the span. The graph is connected, so these exchanges generate every permutation (swap endpoints by going down a path and back except for the last edge). At most $2(N-1)(2N-3)$ pulse intervals per history suffice here, since any permutation is a product of at most $N-1$ transpositions and a path needs at most $2N-3$ adjacent exchanges to swap its endpoints.

For completeness, products of two-site singlets over perfect matchings of the sites, allowing arbitrary pair lengths, span the singlets. Otherwise take a singlet orthogonal to every such product. Contracting it with a singlet on any pair gives a singlet orthogonal to the corresponding products on the remaining sites, hence zero by induction from the two-site case. The original vector is then symmetric under every transposition, as every pair has zero antisymmetric component. A symmetric spin singlet on $`N>0`$ sites is zero. Indeed all $S^z=0$ amplitudes are equal by symmetry and the total raising operator cannot annihilate a nonzero such vector. This proves the spanning claim. Now some matching product has nonzero overlap with $D$. Projecting onto it is a product of factors $(1-\Pi_{ij})/2$, hence a linear combination of permutations, so the span contains that product and by permutation every matching product. Conversely every pulse is spin independent and projection preserves singlets. This proves equality, without supposing that the lowest spin sector of the physical Hamiltonian is known.

## 3. Certified large-size witnesses

The expensive quantity one might try to evaluate is $\langle H^2\rangle_D$. For a strict improvement **two spin configurations suffice**. Here are their local energies $`(HD)_I/D_I`$, each within $10^{-8}$, and very weak rigorous lower bounds on the gain of the larger span in Section 2.

| $N$ | First local energy | Second local energy | Gain exceeds |
|---:|---:|---:|---:|
| 48 | $-19.965154636$ | $-20.097781573$ | $10^{-18}$ |
| 108 | $-44.308078266$ | $-44.816147692$ | $10^{-34}$ |
| 192 | $-79.181778910$ | $-79.319375286$ | $10^{-58}$ |

The following hexadecimal masks give the two $I$'s per size, with bit zero denoting site zero. A set bit means up.

~~~text
 48  d19d99492d36
     76a2933b34c9
108  8e6da38968edb5924c766b1398c
     3a694edab4954a6ab69525aa9a6
192  d1da99cd24d96b66994c926176db6a4d325369cc5a51cc53
     5a2492b6d9ad24c789b6256c32ca659a6b6d96d24ba93b4b
~~~

Here and in the static calculation, Appendix B explains the integer enclosure of the occupied projector $Q$. For these real states choose orthonormal $U$, put $J'=I^c$, and define

```math
 A=Q_{I,J'}=U_IU_{J'}^T,\qquad
 X=Q_{J',J'}A^{-1},\qquad Y=Q_{I,I}A^{-T}.
```

Then $|D_I|=|\det A|$, $`X=U_{J'}U_I^{-1}`$ and $`Y=U_I U_{J'}^{-1}`$. For an unlike bond with up and down positions $r,s$ in the two lists, swapping the two rows changes the two determinants by factors $`X_{sr},Y_{rs}`$. In the site spin basis there is an additional minus sign, since the site permutation of the concatenated lists changes by a transposition. This works even with unsorted lists if that permutation sign is used. The $S^z S^z$ term contributes $N/2$ minus $1/2$ per unlike bond, hence

```math
 \ell_I=\frac{(HD)_I}{D_I}
 =\frac N2-\frac12\sum_{\text{unlike bonds}}(1+X_{sr}Y_{rs}).
 \tag{6}
```

A difference of local energies proves $R\ne0$ without assumptions about nodes elsewhere.

For clarity, the numerical inequalities used to certify (6) follow here. Tildes denote computed dyadics. Each entry of $\widetilde Q$ has error below $2^{-100}$. The program constructs an approximate inverse $V$ of $\widetilde A$ and checks

```math
 \|V\|\le2^{14},\qquad
 \|I-\widetilde A V\|+m\,2^{-100}\|V\|<2^{-74}
```

with the actual projector error substituted for $2^{-100}$. All matrix norms here are Euclidean operator norms, bounded in the code by dimension times maximum absolute entry. Thus $A$ is invertible and $`\|A^{-1}-V\|<2^{-59}`$ by the geometric series. The two products approximating $X,Y$ have errors below $2^{-58}$, and norms below $2^{15}$. Even $2N$ terms in (6) give error below $10^{-8}$, including the displayed rounding.

For a magnitude certificate truncate $\widetilde A$ to denominator $2^{48}$, obtaining $A_s$. Then $`\|A_s-A\|\le2m\,2^{-48}`$ and $`\|A^{-1}\|<2^{15}`$. Thus

```math
 |\det A_s|\le|\det A|(1+2m\,2^{-48}2^{15})^m<2|\det A|
```

for $m\le96$. The verifier takes half the absolute short determinant using fraction-free elimination. In that algorithm each active entry is a bordered minor of the pivot block. The update multiplies two such minors, subtracts the cross product and divides by the previous pivot. This gives the next bordered minor by taking the Schur complement of the common block, so the integer divisions are exact. Pivot row exchanges are tracked.

Finally put $`p_I=|\det U_I|^2`$. Cauchy–Binet gives $`\sum_I p_I=1`$. By the row norm determinant bound and the arithmetic-geometric mean,

```math
 \sqrt{p_I p_{I^c}}\le\left(\prod_i Q_{ii}\right)^{1/2}\le 2^{-m}.
```

Also $`\sum_I\sqrt{p_Ip_{I^c}}\le1`$ by Cauchy–Schwarz. Hence $`\|D\|^2\le 2^{-m}`$. With certified amplitude floors $`u_1,u_2`$ and lower separation $\delta$, retain those two terms of $`\|R\|^2`$ and minimize over a freely chosen common real energy. This gives

```math
 v\ \ge\ v_0=2^m\delta^2\frac{u_1^2u_2^2}{u_1^2+u_2^2}.
```

The table uses the exact rational floors, with $`v_0<1`$ in every case. Their small size reflects discarding almost the entire spin sum.

## 4. Fully relaxed static pair

Use the uniform quarter-turn profile $`a_j=b_j=\pi/2`$ from Section 1 at $p=(0,0)$. Let $M$ be (1) for the **lowest** $m$ orbitals of this modified hopping, filled for both spins. This definition does not require taking a limit from (2).

For individually normalized projected vectors define $S=\langle D|M\rangle$, $C=\langle D|(H-E)|M\rangle$, $\Delta=E(M)-E$. In this paragraph the normalization is implicit. The lower energy shift in their complex span is

```math
 \delta_-=\frac{B_*-\sqrt{B_*^2+4(1-|S|^2)|C|^2}}{2(1-|S|^2)},\qquad
 B_*=\Delta-2\mathrm{Re}(\bar S C).
 \tag{7}
```

This is the lower root of the determinant of the shifted two-by-two Hamiltonian minus $\delta$ times the Gram matrix. The transition element $C$ controls the initial energy slope, which the diagonal cost alone cannot determine.

### Complete spin sums

The masks range over all $\binom{N}{m}$ configurations. Energy entries and shifts below have error less than $10^{-10}$.

| $w\times h$ | $N$ | Configurations | $E(D)$ | $\Delta$ | $\delta_-$ |
|---|---:|---:|---:|---:|---:|
| $2\times2$ | 12 | 924 | $-5.167933023624$ | $+0.187045817212$ | $-0.000129358300$ |
| $2\times3$ | 18 | 48620 | $-7.882208435674$ | $+0.560504091683$ | $-0.000016688888$ |

On the small tori the two sets of changed faces are disjoint, although the hexagons can share a site. On the three larger tori their sites are disjoint as well.

For each state the verifier chooses $m$ columns of $Q$ as orbitals. A nonzero projected norm proves that they span the occupied space. For complex $Q$ it is essential to use **two nonconjugated minors of the same columns** in (1). The real cross-block shortcut used in Section 3 need not hold. All minors are computed by expanding in the last column and reusing the previous order. The program applies $2H$ directly in the site spin basis, adding the amplitudes with spins exchanged on every unlike bond, plus the diagonal $N-\#\text{unlike}$. It forms the integer Gram and Hamiltonian matrices, checks Hermiticity of the cross contraction and bisects the negative root of the unnormalized pencil to width below $10^{-15}$.

For an error bound each component of a projector entry is accurate to $2^{-96}$ before a second truncation to 96 fractional bits. Each complex entry then has error at most $3\cdot2^{-96}$. Each minor matrix has norm at most 1 before perturbation. Telescoping the determinant in its $m$ columns and bounding by products of column lengths gives error at most $m\eta(1+\eta)^{m-1}$, $`\eta=3m\,2^{-96}`$. For the product in (1), including truncating each component to 88 fractional bits, the error is below $2^{-85}$ per amplitude for $m\le9$. The two-column spin matrix therefore has operator error below $2^{-76}$. For the truncated matrix the Gram determinant divided by the trace exceeds $10^{-12}$, as checked by integer comparison. This lower bounds its smallest squared singular value. For any unit coefficient vector the two normalized spin states before and after rounding thus differ by at most $`2\cdot10^6\,2^{-76}`$ in norm (use the triangle inequality for normalization). Multiplying by $`2\|H\|\le18`$ bounds the energy error uniformly, including at either minimizing vector. This is more than sufficient for both differences in the table.

### Large static example and sampling method

For $L=4$ the centres are $(0,0)$ and $(2,2)$. For this subsection use orthonormal occupied columns **before** projection. Call the resulting unnormalized projected vectors $`D_0,M_0`$. Choose the phase of $M_0$ to make the unprojected overlap positive, by cancelling the phase of $`\det(U_D^\dagger U_M)^2`$. In addition to (7), test the fixed trial state

```math
 D_0+0.03 M_0.
```

I chose this coefficient and the profile after exploratory simulations, before running the separate chains used for the estimates below. The fixed test avoids optimizing the coefficient on those data.

At configuration $I$ write $d,a$ for the amplitudes of $`D_0,M_0`$, and $b,c$ for the amplitudes after applying $H+0.43N$ to the respective states. The constant is a numerical centering term. Sample with weight $W=|d|^2+|a|^2$. For instance, use the averages of

```math
 \frac{|d|^2}{W},\quad \frac{d^*a}{W},\quad
 \frac{d^*b}{W},\quad\frac{a^*c}{W},\quad
 \frac{b^*a+d^*c}{2W}
```

for the norm fraction, overlap and shifted matrix entries up to their common normalizer. At a simultaneous node the corresponding unweighted terms vanish. The code measures both cross estimates separately as a diagnostic. From the averages, undo the center, normalize for (7), and use the measured squared norm ratio for the fixed trial. With $`\rho=\|M_0\|/\|D_0\|`$ its energy shift is

```math
 \frac{2(0.03)\rho\mathrm{Re} C+(0.03)^2\rho^2\Delta}
 {1+2(0.03)\rho\mathrm{Re} S+(0.03)^2\rho^2}.
```

A proposal chooses a uniform bond with probability $3/4$ (like spins give a self-loop) or a uniform up and a uniform down site otherwise. The proposal is symmetric, so acceptance with $\min(1,W'/W)$ preserves the target. We use 24 independently seeded chains, 4800 burn-in proposals each and 18000 measurements per chain, spaced by eight proposals. The seeds are $`3203107+101k,\ 0\le k<24`$. The hopping eigensolver is cyclic Jacobi. The sampler uses (6) with $`X=U_{I^c}U_I^{-1}`$, $`Y=U_I U_{I^c}^{-1}`$ also for complex $U$. If lists are maintained in swap order the common site permutation sign cancels in all measured products. For a swap at positions $r,s$, the rank-one update for $X$ is

```math
 X'=X-\frac{(X_{:r}+e_s)(X_{s:}-e_r^T)}{X_{sr}},
```

as follows by replacing one row in each of the two orbital matrices. Interchange $X,Y$ and $r,s$ for the other update. The code checks the updated weight, refreshes from scratch every 80 accepted moves and uses fresh determinants around singular updates. At numerical nodes the Hamiltonian amplitude is obtained from the exchanged configurations directly. The floating estimators are also tested on all 924 configurations of the 12-site example against the integer result.

The following are point estimates with one standard error from deleting one chain at a time. For a statistic with leave-one-chain values $x_j$ the error estimate is $`\sqrt{(23/24)\sum_j(x_j-\bar x)^2}`$.

| 48-site quantity | Estimate | Standard error |
|---|---:|---:|
| $E(D)/N$ | $-0.42931285$ | $0.00004194$ |
| Static pair cost $\Delta$ | $+0.538351$ | $0.002382$ |
| $\mathrm{Re}S$ | $0.215052$ | $0.001650$ |
| $\mathrm{Im}S$ | $-0.000255$ | $0.001982$ |
| $\mathrm{Re}C$ | $-0.018834$ | $0.001424$ |
| $\mathrm{Im}C$ | $0.000662$ | $0.001014$ |
| Fixed mixture shift | $-0.00063787$ | $0.00008525$ |
| Two-state minimum shift | $-0.00064922$ | $0.00009815$ |

The 48-site energy improvement is small, about $1.35\times10^{-5}J$ per site for the fitted combination. The two halves of the chains independently give fixed-mixture shifts of $-0.0007270$ and $-0.0005486$. Acceptance was $0.21136$. The difference between the real parts of the two normalized cross estimates was $-0.00206\pm0.00117$, and the imaginary part of the pair energy was $-0.00069\pm0.00213$, both consistent with zero at two standard errors.

A preliminary long run triggered the determinant refresh check and was discarded. The final code screens large inverse entries at numerical nodes, rebuilds near singular swaps and checks every accepted weight. Repeating all chains from the specified seeds gave a maximum relative amplitude discrepancy of $1.02\times10^{-10}$ at refreshes, scaled by $\sqrt W$. There were 183 measurements at which one amplitude was treated as zero. These diagnostics and the small-system cross-check do not prove convergence. The standard errors exclude systematic error from finite burn-in, possible poor mixing or disconnected support, and numerical thresholds. The fitted minimum can also have downward selection bias. The fixed mixture provides the separate test of the sign.

## 5. Comparison to the proposal and limitations

[Iqbal, Becca, Sorella and Poilblanc, Phys. Rev. B 87, 060405(R) (2013)](https://doi.org/10.1103/PhysRevB.87.060405) use mixed fermion boundary conditions and improve projected states by applying powers of the spin Hamiltonian. Their [Table I and closing discussion](https://arxiv.org/abs/1209.1858) report, for example, $-0.4293510(4)$ per site at 48 sites before Lanczos improvement and $-0.4352562(3)$ after one step. They raise the problem of including local monopole fluctuations. The small-cluster precedent they cite uses [Schwinger bosons and vison insertions](https://arxiv.org/abs/1110.0254). Equation (5) explains exactly how a family of switch histories can recover at least the one-step space. The one-determinant result proves strict improvement over the bare state. It gives no advantage guarantee over their Lanczos calculation.

[Budaraju, Iqbal, Becca and Poilblanc, Phys. Rev. B 108, L201116 (2023)](https://doi.org/10.1103/PhysRevB.108.L201116) distribute the same additional flux in every unit cell, including $2\pi/L^2$ per cell for a single quantum, with an additional intracell redistribution parameter. Their [construction and energy comparison](https://arxiv.org/abs/2307.01149) concern a different family. Here the torus has zero total added charge and the relative field lives on eight faces. We use interference between projected states. A positive diagonal defect cost is perfectly consistent with a lowering from the cross term. A related [triangular-lattice study](https://doi.org/10.1103/PhysRevB.111.125150) also treats localized $\pi$ fluxes on triangular plaquettes. The present cores each carry a whole quantum on the kagome lattice.

The finite-time proof isolates a variational effect. It does not show that quantized flux is necessary for improvement. Indeed the analytic span argument can also work on other open phase intervals. Nor does it identify a gap, a scaling dimension, or the energy density of an optimized finite-density gas. The two small static calculations and the 48-site sampling test concern one particular profile. A rigorous large-size statement restricted to fully relaxed static determinants remains separate from the finite-duration theorem.

## Appendix A. Why the exponential sum cannot cancel

Here is a proof of the special form of Lindemann–Weierstrass used above. Suppose a nonempty sum of exponentials of distinct algebraic numbers with nonzero algebraic coefficients vanishes. Work in a finite Galois extension containing all data. Form the corresponding formal sum with symbols $X^\alpha$ and multiplication $X^\alpha X^\beta=X^{\alpha+\beta}$. Finite nonzero sums have nonzero product, by taking the largest exponents in lexicographic order on their real and imaginary parts. Evaluation $X^\alpha\mapsto e^\alpha$ is multiplicative.

Multiply together all Galois transforms acting **only on the coefficients**, fixing the exponent labels. This yields rational coefficients and still evaluates to zero, since the original factor occurs. Clear denominators. Then multiply all Galois transforms acting on the exponent labels. The nonzero result now has integer coefficients constant on Galois orbits. Multiply it by its reflection $X^\alpha\mapsto X^{-\alpha}$. The constant coefficient is a positive sum of squares. We have obtained

```math
 b_0+\sum_{\alpha\in T} b_\alpha e^\alpha=0
```

with $`b_0>0`$, nonzero distinct algebraic $\alpha$, integer coefficients and Galois-invariant data. The set $T$ cannot be empty.

Choose $f(x)=a\prod_{\alpha\in T}(x-\alpha)$ with positive integer $a$ clearing the rational denominators, so $f\in\mathbb Z[x]$ and $a\alpha$ is an algebraic integer by the rescaled monic equation. For primes $p\nmid a b_0 f(0)$ set

```math
 q=x^{p-1}f(x)^p,\quad m_*=\deg q,\quad
 g=\frac{a^{m_*}q}{(p-1)!},\quad G=\sum_{j=0}^{m_*}g^{(j)}.
```

At zero the derivatives below order $p-1$ vanish, order $p-1$ gives $`a^{m_*}f(0)^p`$, and higher orders are integers divisible by $p$. At $\alpha$ all derivatives below order $p$ vanish and all others are $p$ times algebraic integers, since $j!/(p-1)!$ is a multiple of $p$ for $j\ge p$, and the factor $`a^{m_*}`$ clears powers of $\alpha$. Thus $\sum b_\alpha G(\alpha)/p$ over $T$ is a Galois-invariant algebraic integer, hence an integer. It follows that $`b_0 G(0)+\sum b_\alpha G(\alpha)`$ is a nonzero integer.

But $G-G'=g$, so integration on the straight segment gives

```math
 e^\alpha G(0)-G(\alpha)=e^\alpha\int_0^\alpha e^{-x}g(x)\,dx .
```

After weighting and summing, the left side is the negative of that integer. The right side tends to zero, bounded in absolute value by $C^p/(p-1)!$ for a fixed constant $C$ since there are finitely many compact segments and $`m_*`$ is linear in $p$. This contradiction proves the needed independence.

## Appendix B. Occupied-projector certificate

The hopping matrices used for numerical certificates have entries $0,\pm1,\pm i$. For a complex matrix use the real representation $`\left(\begin{smallmatrix}\mathrm{Re}h&-\mathrm{Im}h\\\mathrm{Im}h&\mathrm{Re}h\end{smallmatrix}\right)`$ which doubles every multiplicity. Call the resulting dimension $n$. The cut $\mu$ is $-6/8$ in all bare cases and $1/8,-2/8$ in the 12- and 18-site static pair cases. Start from $X_0=(\mu I-h)/8$, symmetric with norm at most 1 by row sums. In exact arithmetic iterate

```math
 X_{k+1}=F(X_k),\qquad F(x)=(3x-x^3)/2 .
```

The real interval $[-1,1]$ is preserved, signs are preserved and zero stays zero. All exact iterates have the original eigenvectors.

The verifier uses integer units of $1/B$, $B=2^{164}$, truncating toward zero after each matrix product and the division by two. For the real bare cases only six rows of each product are needed. Translate them by even $x$ shifts and arbitrary $y$ shifts with sign $-1$ for crossing the seam. The hopping covariance is checked explicitly, the first six rows never wrap in $y$ under those shifts, and odd rounding preserves the covariance. This reproduces full rounded multiplication.

Let $\widetilde X$ approximate the exact iterate $X$ with operator error at most $r/B$. Initially $r=0$. When $`r/B<1/10`$, $`\|\widetilde X\|\le1.1`$, so the difference of cubes has norm at most $(1+1.1+1.1^2)r/B$ by telescoping. Each entrywise truncation costs at most $n/B$ in operator norm. Computing first the rounded square $Y$, then the rounded $\widetilde X Y$, then the rounded half difference therefore permits the conservative recurrence $r\gets 9r+3n$. Its premise is checked every iteration.

On termination the larger of the absolute row and column sum norms of $Y-I$ is $`\delta/B<10n/B`$. Thus $`\|X^2-I\|\le(2.1r+n+\delta)/B<1`$, excluding any eigenvalue at the cut. For $|x|\le1,\ x\ne0$, the distance to its sign is $1-|x|\le1-x^2$. The computed $\widetilde X$ is therefore within $e/B$, $e=4r+n+\delta$, of $\mathrm{sign}(\mu I-h)$. The verifier checks $`ne/B<1/4`$ and $|\mathrm{tr}\widetilde X|\le ne/B$. The exact sign trace is an integer of magnitude below $1/2$, so precisely half the orbitals lie below the cut. Taking $(I+\widetilde X)/2$ and flooring gives the required entrywise enclosure of $Q$ with radius $(e+1)/B$. Ranks, residuals, amplitude floors and variational signs in the certificates are checked using integers and rational numbers.

## Reproduction

Run with Python 3 from the directory containing the three deliverables.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -u verify_all.py > verification_output.txt
~~~

The default includes sampling. Add the argument --exact-only to skip that run while retaining the exhaustive floating estimator cross-check. No packages or external inputs are needed. The verifier refuses optimized Python, exercises a missing-link negative control and fails explicitly on a violated certificate. Floating eigensolvers and sampling can give platform-dependent last digits or Monte Carlo trajectories. Only the enclosure arguments and integer checks support the rigorous claims.
