# Soft-mode restoration in cubic CsPbI₃ at fixed electric-field derivative

**PC-11347 · Partial Result · Revision 2**

> **What changed in revision 2.** The review of 2026-12-30 found that the thermal fit of §4 had no long-range dipole (LO–TO) term, while the harmonic baseline had one. That finding is correct. The MD potential is a short-range NEP3 model with no electrostatics (§4.3). The thermal stiffness now contains the same long-range term $\Delta L=L-J(L)$ that the harmonic baseline adds to its own short-range interpolant. The models $I$ and $F$, the uniform bound and all dependent numbers are recomputed and certified. The revision-1 fit stays in the verifier as the labelled row `nodip`. The literal sum $C^{-1}+L$ described in the review breaks the acoustic sum rule. It is evaluated as the diagnostic `plusL` but not used (§4.3). The uniform bound changes from $0.30<\Gamma_F/\Gamma_H<0.42$ to $0.37<\Gamma_F/\Gamma_H<0.52$.

## 1. Claim and scope

How much can the answer change when the retained modes are updated too? I find opposite signs for two operations on the same Brillouin-zone grid. I use published harmonic field calculations and a separate cubic molecular dynamics (MD) trajectory at nominal 600 K. I fit an effective harmonic model to static displacement fluctuations. I then add the long-range dipole term of the harmonic baseline. The electron sees the **same harmonic electric-field derivative** in all the comparisons. In particular, I make no finite-temperature estimate of that derivative.

**Finite-model theorem.** Under the definitions and input conventions in §§2–6, let $H$ be the 0.1 THz harmonic cutoff calculation. Let $I$ be its completion with projected thermal stiffness on the excluded subspaces alone. Let $F$ be the complete thermal fit. $I$ and $F$ contain the same long-range dipole term as $H$ (§4.3). On the $8^3$ grid at 600 K, the following enclosures hold. Spectral entries are integrated weights in THz. $\Gamma_2$ is the nonlinear inverse lifetime at electron energy $1.5 k_BT$, in ps$^{-1}$. Loss is $100(1-\mu_{1+2}/\mu_1)$ in percent, using one and the same linear channel.

| Model | Total | $[0,1)$ THz | $[2,3)$ THz | $\Gamma_2$ | Loss |
|---|---:|---:|---:|---:|---:|
| $H$ | 0.56109–0.56110 | 0.19420–0.19421 | 0.05176–0.05177 | 140.82–140.86 | 22.25–22.57 |
| $I$ | 0.65061–0.65062 | 0.20536–0.20537 | 0.11081–0.11082 | 153.65–153.69 | 23.80–24.14 |
| $F$ | 0.33723–0.33724 | 0.04582–0.04583 | 0.08555–0.08556 | 60.68–60.70 | 11.00–11.18 |

The sign of the spectral change depends on the frequency band. The scattering rate decreases for **every** electron kinetic energy $E\ge0$ in the parabolic model, with the uniform bound

$$
0.37 < \Gamma_{2,F}(E)/\Gamma_{2,H}(E) < 0.52.
$$

The certified envelope is [0.3736, 0.5154]. This implies lower transport loss for any common positive linear rate and common nonnegative mobility weights giving finite nonzero mobilities. It also tolerates a uniform multiplicative change $s$ of the thermal vertex with $0.52s^2<1$ for the upper comparison. Arbitrary matrix changes would require additional information.

**Dipole weight.** The weight $\lambda$ of the dipole term in a short-range MD fit is a model choice (§4.3). The theorem uses $\lambda=1$. The verifier also certifies $\lambda=0$ (the revision-1 fit) and $\lambda=1/2$. Their envelopes of $\Gamma_{2,F}/\Gamma_{2,H}$ are [0.3125, 0.4170] and [0.3274, 0.4546]. So the all-energy decrease holds for each certified weight, with a ratio between 0.31 and 0.52 overall. The thermal stiffness stays positive definite for all $\lambda\in[0,6/5]$ and fails at $\lambda=5/4$.

These are statements about a specified finite computation. The sampling variability, different interatomic models, the dipole weight, finite wavevector resolution, and errors of the physical approximations fall outside the arithmetic intervals. The area sign even reverses on a coarser grid (§7). I do not infer that 600 K phonons describe cubic material at 300 K.

## 2. Spectral measure and a check independent of line placement

The physical inputs are the scalar long-range approximation and the lowest-order two-phonon self energy in [the problem paper, Eqs. (1)–(12)](https://arxiv.org/html/2603.10954v1) and [its microscopic theory](https://arxiv.org/abs/2412.09470). I take these as model assumptions. Frequencies $f=\omega/(2\pi\,10^{12})$ are numerical values in THz. Write $b=h\,10^{12}/(k_BT)=662607015/(13806490\,T)$ and $n(y)=1/(\exp y-1)$. The spectral measure in these coordinates integrates the scalar $\mathcal T(2\pi\,10^{12} f)$ against $df$. A delta function in angular frequency therefore incurs the corresponding inverse Jacobian.

Let $P_a$ be mutually orthogonal real spectral projectors of the mass-weighted phonon model at one reduced $q$. Use the position-inclusive Bloch convention. $i B_d$ is the harmonic derivative of the squared-frequency matrix in THz$^2$ per V/Å in direction $d$, with $B_d$ real skew. Write

$$
w_{ac}=\sum_{d=1}^3\operatorname{tr}(P_a B_d P_c B_d^{\mathsf T}),\qquad
K=\frac{21876.91262642702}{6.276^3}\left(\frac{0.004135667}{2}\right)^2.
$$

The spectral measure is a sum over unordered blocks. For an orbit of size $m$ on a grid of side $N$ its contribution for a pair, relabelled to have $f\le g$, is

$$
\frac{K m(2-\mathbf1_{a=c}) w_{ac}}{3N^3fg}
\left[
(1+n(bf)+n(bg))\delta_{f+g}
+(n(bf)-n(bg))\delta_{g-f}
\right]. \tag{1}
$$

Here $\delta_z$ has unit mass. The term at zero with zero coefficient is omitted before electronic integration. This is the discrete spectral-measure convention throughout. A limit of nonzero frequency splittings inside a multiplet can be singular and is not used.

To derive (1), substitute the matrix element of Eq. (6) into Eq. (5) of the problem paper. In the units of [the public implementation, functions Y_interpolate and Tomega_LATO_smearing](https://github.com/MHoutput/1e2ph-spectral/blob/ba2104c4d6752cde24538dbbca57f7d637df995f/phonopyReaders.py), the amplitude in Å is $0.004135667/2$ times the projected derivative divided by $\sqrt{fg}$. The normalized-zone average replaces the reciprocal integral divided by $(2\pi)^3$ with the average divided by cell volume. The conversion of $e^2/(2h\epsilon_0)$ with Å and THz units gives the quoted 21876.91262642702. I use the displayed decimals as model constants. Squaring and summing the matrix elements within the two blocks gives the squared Frobenius norm $\|P_a B_d P_c\|_F^2$. This establishes invariance under changes of basis within each block. Cubic averaging makes the diagonal scalar one third of the trace over field directions. Transposition gives equal norms for the two orders of distinct blocks. A single block already counts all its internal ordered pairs.

Adding the two coefficients in brackets gives $1+2n(b\min(f,g))$. Thus the **total** weight for fixed projected vertex decreases when either frequency increases, even though an individual difference coefficient can grow. This identity is also checked numerically. With the same retained frequencies and projectors the difference $I-H$ consists of positive measures. The theorem exposes what happens when this condition is removed.

## 3. Source data and harmonic matrices

All online sources below are for provenance. The verifier reads no external data. It contains three compressed arrays of signed big-endian 64-bit integers with SHA-256 checks. The arrays and digests are unchanged from revision 1. The numerical theorem starts from these arrays. Acquisition and reduction to the arrays are empirical inputs.

### 3.1 Harmonic fields

Use the [public data directory at commit ba2104c4](https://github.com/MHoutput/1e2ph-spectral/tree/ba2104c4d6752cde24538dbbca57f7d637df995f/data/CsPbI3), files `CsPbI3_a6.276_EDIFF1e-08_disp0.005_E{field}z_super222.yaml` and `BORN_CsPbI3_a6.276_EDIFF1e-08_disp0.005.txt`. `MODES` contains, in order of fields 0.0, 0.0025, −0.0025, then in YAML point and band order, the signed frequency times $10^{10}$ followed by the 15 complex components as alternating real and imaginary parts times $10^{14}$. All those digits come directly from the decimal strings. The eight wavevectors are corners with coordinates 0 or $1/2$, first coordinate changing fastest. The atom order is Cs, Pb, and I on the $x,y,z$ bonds. Positions are $(1,1,1)/2,0,e_x/2,e_y/2,e_z/2$.

For each field form $D=\sum_j f_j|f_j|v_jv_j^\dagger$. Take $\operatorname{Re}D(0)$ for the harmonic matrix and $\operatorname{Im}(D(+)-D(-))/0.005$ for $B_z$. The field is odd under inversion, the zero-field crystal is centrosymmetric and real-space force constants are real. In this gauge inversion relates $q$ to $-q$ and complex conjugation does likewise. Hence the zero-field matrix is real and the field derivative imaginary. Project onto cubic symmetry by averaging axis permutations, permuting both Cartesian and iodine labels. For component $d$ average those permutations taking $d$ to $z$. For the zero-field matrix use all six. For a component pair $i,j$ a reflection of axis $k$ acts by the sign

$$
(-1)^{[\alpha_i=k]+[\alpha_j=k]+[d=k]},
$$

with the last indicator absent for $D$. At a corner reflection also contributes a Bloch sign $-1$ precisely when the coordinate is $1/2$ and the two atomic positions differ on that axis. Only entries where the signs agree survive. These operations define `project`.

### 3.2 Interpolation and the long-range term

Use $q=k/8$ with representative integers $0\le k_1\le k_2\le k_3\le4$, excluding zero. Sum with the size of the orbit under signed permutations modulo 8. There are 34 representatives of 511 nonzero points. The $\Gamma$ vertex vanishes by inversion, and its contribution is set to zero. The denominator remains 512. For a $4^3$ test retain only even triples and use 64.

Define a cardinal interpolator $J$ entrywise. In each direction, the two weights for the zero and half corners are $\cos(\pi q_i),\sin(\pi q_i)$ if the basis positions differ, and their squares if they agree. Multiply the three weights and sum over corners. This is the shortest-image interpolant for the $2^3$ supercell. For equal coordinates the real-space separations are zero and a tied pair $\pm1$, giving the span of $1,\cos(2\pi q_i)$. For unequal coordinates the separations are $\pm1/2$, giving the span of $\cos(\pi q_i),\sin(\pi q_i)$. Interpolation at 0 and $1/2$ gives the stated basis in either case. At a corner the weights are 1 for that corner and 0 for the others, so $J$ reproduces corner values exactly.

Use $J B_d$ without any additional field derivative. For the harmonic control use $J(D-L)+L$, with the reciprocal dipole term

$$
L_{ij}(q)=\frac{178.90167953492337\,Z_i Z_j}
 {5.964064\sqrt{M_i M_j}}
\sum_{\substack{G\in\mathbb Z^3\\0<|q+G|\le5}}
 (-1)^{2G\cdot(\tau_i-\tau_j)}
 \frac{(q+G)_{\alpha_i}(q+G)_{\alpha_j}}{|q+G|^2}
 e^{-1.3351413868608546|q+G|^2}.
$$

Here masses in u are 132.905452, 207.2, and 126.904470. The diagonal effective charges are 1.37817, 4.84271, −4.67850 along an iodine bond and −0.77119 transverse to it. Their sum over the five sites vanishes in each direction. The coefficient incorporates the cell volume and conversion to THz squared. This is a specified variant of the reciprocal correction in the public implementation. The damping is based on $10\log(10)/(225/\pi)^{2/3}$, the truncation is radial in $q+G$, and a constant on-site subtraction cancels in $L-JL$. Symmetry projection, truncation, and the mesh are explicit choices. No equality to the published interpolator at arbitrary $q$ is assumed. Section 6 specifies rounding in this matrix definition.

Define the long-range term of the baseline

$$
\Delta L(q)=L(q)-(JL)(q),
$$

where $JL$ interpolates the eight corner values $L(g)$. Since $J$ is linear, $H=J(D)+\Delta L$ up to one rounding unit. $J(D)$ is the short-range interpolant of the DFT corner data. $\Delta L$ is the only long-range term of the harmonic baseline. It vanishes at the eight corners; the verifier checks $J(L)=L$ there.

## 4. Finite-temperature fit from a public trajectory

### 4.1 An independently reproducible reduction

I used [*CsPbI3 MD trajectories in NETCDF format*, Fransson and Erhart, DOI 10.5281/zenodo.21339416](https://zenodo.org/records/21339416) (CC BY 4.0), the size-8, T600 member of `md_runs_netcdf.tar`. This is my reduction of the trajectory. The deposited `run.in` specifies the potential file `CsPbI3-CX/generation-4/model/nepmodel_full/nep.txt`, a 600 K Langevin preparation for 100000 steps, then constant-energy dynamics with step 2 fs and saving every 50 steps. Section 4.3 gives the potential type. The cubic periodic cell has side 50.52841857775379 Å. The model uses the **nominal** temperature. The simple kinetic estimate $\sum m v^2/(3N_{\rm atoms} k_B)$ averaged over the selected snapshots is about 591 K. Treating the constant-energy sample as representative of a thermal cubic ensemble is an approximation.

These details specify the sampling and parsing, including byte positions for a range-based reproduction.

* The `movie.nc` payload begins at zero-based byte 15150736384 of the uncompressed tar. Take its 900-byte header and records with zero-based index $300+600j+t$, $j=0,\ldots,15$, $t=0,1,2,3$, in that order. Each record is 133176 bytes. Its relative offset is 900 plus its index times 133176. The SHA-256 of the header followed by the 64 selected records is `210b702dd13b5afca1f6d50fe731dad52d1d16d595090f1ba51f6cb756528ce7`.
* Read 7 big-endian binary64 values for time in ps, three lengths and three angles. Then read 7680 binary64 coordinates in Å, 7680 velocities in Å/ps, and 2560 big-endian int32 types. Times follow $200.1+0.1\,\mathrm{index}$ ps. Type sequences are repetitions of $(0,1,2,2,2)$. I checked times, types, equal side lengths and right angles. Four adjacent frames constitute one window. Windows are 60 ps apart. No independence of adjacent samples is assumed.
* Use the `model.xyz` ordering, primitive cells $r\in\{0,\dots,7\}^3$, last index fastest. Relative to a Cs origin the positions in the file are $(000),(111),(110),(101),(011)$ in half lattice units, i.e. Cs, Pb, $\mathrm I_z,\mathrm I_y,\mathrm I_x$. Subtract the ideal coordinates using $a_{\rm MD}=6.316052322219224$ Å per cell, reduce each component to its nearest periodic image using the box length, then permute the three I sites to $x,y,z$ order. The largest absolute displacement component in this selection was about 2.286 Å. No reference-site reassignment or fit to the transport target was used.

For each nonzero $q=k/8$, form the classical displacement transform in Å,

$$
U_i(q)=\sum_r u_i(r)\exp[-2\pi i q\cdot(r+\tau_i^{\rm MD})].
$$

The origin change from Cs to Pb produces an overall phase that cancels. The basis coordinates must accompany the actual cell indices in this transform. For each signed axis permutation $g e_d=s_d e_{p(d)}$, let $gi$ denote the corresponding permutation of the site and Cartesian indices, excluding the sign. In each half $h=0,1$ of the windows compute

$$
C^h_{il}(q)=
\frac{(2\pi\,10^{12})^2\,10^{-20}\,(1.6605390666\,10^{-27})\sqrt{M_i M_l}}
 {k_B\,600\cdot512\cdot48\cdot32}
\sum_{\text{frames in }h}\sum_g
s_{\alpha_i}s_{\alpha_l}\operatorname{Re}
\{U_{gi}(gq)\overline{U_{gl}(gq)}\}. \tag{2}
$$

Here $k_B=1.380649\,10^{-23}$ J/K. Keep signed $gq$ in the basis phase, even when the cell Fourier index wraps. The average imposes cubic symmetry. By translational symmetry a nonzero $q$ has mean zero in the model. I use the second moment about the ideal sites, without separate mean subtraction in each short window. Only nonzero $q$ enter.

For clarity, my preprocessing used binary64 for this step, with a radix-two cell FFT (axes $z,y,x$, negative exponent), accumulation of cell-transform outer products over each half, followed by the signed permutations and basis phases. Round each lower triangle times $10^{12}$ to integers. The order in `COV` is half, lexicographic representative $k$, then row $i$ and column $0\le l\le i$. The stored values, divided by $10^{12}$ in THz$^{-2}$, define the input. Alternative summation orders can change final digits. The arithmetic proof does not certify this reduction from raw trajectory bytes. It certifies the calculation with the supplied reduced observations. Use $C=(C^0+C^1)/2$ unless specified.

### 4.2 Why invert a covariance?

For a classical harmonic mass-weighted normal coordinate of angular frequency $\Omega$, integrating the derivative of $x\exp[-\Omega^2 x^2/(2k_BT)]$ on the line gives variance $k_BT/\Omega^2$. Orthogonally diagonalize the quadratic form and convert units. The second moment (2) for this Gaussian is exactly the inverse squared-frequency matrix. More generally the zero-mean Gaussian negative log likelihood per observation, up to scaling and constants, is $\operatorname{tr}(DC)-\log\det D$. Set $A=C^{1/2}DC^{1/2}$. Minimizing reduces to minimizing $\sum_i(a_i-\log a_i)$ on the positive eigenvalues $a_i$ of $A$, uniquely at $A=1$. For the restricted form $D=\sum_a d_aP_a$ the separate minima instead give

$$
d_a^{-1}=c_a=\operatorname{tr}(P_a C)/\operatorname{rank}(P_a).
$$

This fixes the stiffness of the MD potential, $C^{-1}$ or $d_a=1/c_a$. The verifier checks positivity. The dipole term of §4.3 is a fixed model addition to this stiffness. It is not fitted. The covariance fit is a static approximation to an anharmonic distribution. It provides frequencies and eigenvectors even if a dynamical peak is broad or overdamped. It makes no claim to recover a measured peak or lifetime.

| Verifier label | Prescription |
|---|---|
| `cut` ($H$) | Keep harmonic squared eigenvalues at least $0.1^2$. Remove the rest, including imaginary branches. |
| `insert` ($I$) | Keep exactly those retained blocks. On each omitted harmonic projector use $f^2=1/c_a+\operatorname{tr}(P_a\Delta L)/\operatorname{rank}P_a$. |
| `diag` | Use the same $f^2$ on every harmonic projector. |
| `full` ($F$) | Use all projectors of $K_1=C^{-1}+\Delta L$, with frequencies the square roots of its eigenvalues. |
| `0`, `1` | Repeat `full` with the inverse covariance of each time half. |
| `c05`, `c20` | Harmonic controls with cutoffs 0.05 and 0.2 THz. |
| `nodip` | Revision-1 fit: projectors of $C$, frequencies the inverse square roots of its eigenvalues ($\lambda=0$). |
| `half` | `full` with $K_{1/2}=C^{-1}+\Delta L/2$. |
| `plusL` | Diagnostic $C^{-1}+L$ from the review. It breaks the acoustic sum rule and is not a model of this work (§4.3). |

Within numerically unresolved clusters use the mean eigenvalue of the matrix being diagonalized, with the whole cluster projector (§6). This rule applies before inversion or square root. The common harmonic field derivative is always projected into the chosen modes. No branch tracking is needed.

### 4.3 Long-range dipole term in the thermal stiffness (revision 2)

**What the MD potential contains.** The size-8, T600 member carries its own `run.in` and GPUMD log. In the uncompressed tar, the `run.in` payload is 340 bytes at zero-based byte 16484910080, SHA-256 `874e6a8673f7ee16bf24a5cda2997c79482ba1aa0a290ade5a545ea66b6b77ee`. The `log_test` payload is 4641 bytes at byte 16484912128, SHA-256 `0d05f53648617a52a8004fb112d0b086d1b6bab7a6ce0b5a4c269b544dd1c2e6`. The log reports GPUMD version 3.8, 2560 atoms and box length 50.528418578 Å. It reports "the NEP3 potential with 3 atom types", radial cutoff 8 Å and angular cutoff 4 Å. In [GPUMD v3.8 (commit 73aece36)](https://github.com/brucefan1983/GPUMD/tree/v3.8/src/force), NEP3 builds site energies from neighbours inside these cutoffs. The files `src/force/nep3.cu` and `nep3.cuh` contain no Ewald, Coulomb, charge or dipole term. So the trajectory has no macroscopic electric field, and its covariance has no LO–TO splitting.

The verifier confirms this on the stored data. At $q=(0,0,1)/8$ the top frequency of $C^{-1}$ lies in [2.18907, 2.18908] THz. The harmonic baseline $H$ gives [3.91159, 3.91160] THz. This is the observation in the review. The revision-1 fit therefore compared a model with the dipole term ($H$) to one without it.

**Definition.** For a weight $\lambda$, the thermal stiffness is

$$
K_\lambda(q)=C(q)^{-1}+\lambda\,\Delta L(q),\qquad \Delta L=L-JL\ \text{(§3.2)}.
$$

$F$ uses $\lambda=1$. Then $F$ and $H$ contain the same long-range term, and

$$
K_1=H+\bigl[C^{-1}-J(D)\bigr].
$$

The thermal fit changes only the short-range part, $J(D)\to C^{-1}$. For $I$ and `diag` the harmonic projectors stay fixed. Their stiffness is $d_a=1/c_a+\lambda\operatorname{tr}(P_a\Delta L)/\operatorname{rank}P_a$. This adds the Frobenius-orthogonal projection of $\lambda\Delta L$ onto the span of the fixed projectors, so the restricted form of §4.2 is kept.

The verifier certifies these properties of $\lambda=1$.

1. $\Delta L$ vanishes at the eight corners. There $H$ equals the DFT supercell data and $K_1=C^{-1}$. In particular the M and R tilt frequencies of $I$ are unchanged from revision 1.
2. $\Delta L$ keeps the acoustic branch. It vanishes at $\Gamma$. Its $G=0$ part annihilates a uniform translation, because the charges sum to zero in each direction. At $q=(0,0,1)/8$ the lowest frequency of $K_1$ is [0.17183, 0.17184] THz. $C^{-1}$ gives [0.16974, 0.16975] and $H$ gives [0.17004, 0.17005].
3. $\Delta L$ restores the LO branch. The top frequency of $K_1$ at $q=(0,0,1)/8$ is [3.57210, 3.57211] THz. The remaining difference from $H$ is $C^{-1}-J(D)$, which is short-range by construction.

**Why not $C^{-1}+L$.** The review added $L$ itself to the inverse covariance. That is not the baseline's construction. $L$ contains an on-site part that cancels in $J(D-L)+L$ but not in $C^{-1}+L$. The Rayleigh quotient of $L(\Gamma)$ for a uniform mass-weighted translation lies in [2.52215, 2.52216] THz². It is not zero, so $C^{-1}+L$ violates the acoustic sum rule. At $q=(0,0,1)/8$ its lowest frequency is [0.74961, 0.74962] THz, against about 0.17 THz for $H$ and $C^{-1}$. It also adds $L$ at the corners, where the baseline adds nothing to the DFT data. The verifier also tests the standard on-site completion $T_{\kappa\alpha,\kappa\beta}=-\sum_{\kappa'}L_{\kappa\alpha,\kappa'\beta}(\Gamma)\sqrt{M_{\kappa'}/M_\kappa}$. Then $C^{-1}+L+T$ at $q=(0,0,1)/8$ has lowest squared frequency [−2.44443, −2.44442] THz², which is unstable. I read this as double counting. A NEP is a machine-learned fit to electronic-structure reference data, which contain the full Coulomb interaction. Within its cutoffs the fit can represent the short-range part of that interaction. Adding all of $L$ then counts that part a second time. For transparency the verifier still evaluates $C^{-1}+L$ as `plusL`. It gives $\Gamma_2$ of 11.13 ps$^{-1}$ at $x=1.5$ and an all-energy ratio to $H$ of [0.0545, 0.0988]. This is the large change reported in the review. I do not use it, because of the sum-rule violation.

**Range of the weight.** The data do not fix the weight that matches the NEP. The verifier certifies that $K_\lambda$ is positive definite on all 34 stars for $\lambda=0$ and $\lambda=6/5$ (lowest squared frequency [0.01541, 0.01542] THz² at $(0,4,4)/8$ in both). $K_\lambda$ is affine in $\lambda$, and a convex combination of positive definite matrices is positive definite. So $K_\lambda$ is positive definite for all $\lambda\in[0,6/5]$. At $\lambda=5/4$ the star $(1,1,2)/8$ has lowest squared frequency [−0.00132, −0.00131] THz². Thus the dipole term destabilizes the 600 K fit at some $\lambda\in(6/5,5/4]$. This threshold exceeds the chosen $\lambda=1$ by 20% to 25%. I report $\lambda=0$ and $\lambda=1/2$ as certified sensitivity rows. As a rough range check, not a derivation: the $2^3$ interpolant represents separations $|d_\alpha|\le a$ on each axis, a cube of volume $8a^3$. The 8 Å radial sphere of the NEP has volume about $8.5a_{\rm MD}^3$. So the two cover comparable neighbour shells.

An uncertified floating-point exploration also tried a sharp real-space truncation of the Fourier coefficients of $L$ at 8 Å, with the on-site sum rule imposed. It made the transverse acoustic branch at $q=(0,0,1)/8$ imaginary. A sharp cutoff of the $1/r^3$ tail changes the acoustic $q^2$ terms. I do not use or certify that variant. `verify_all.py` does not reproduce it.

### 4.4 Restored tilt points

The $8^3$ insertion restores 696 mode occurrences counting star multiplicity away from $\Gamma$. In particular the excluded rank-one M and rank-three R blocks acquire projected frequencies in [0.12414, 0.12415] and [0.19047, 0.19048] THz. Their stars add [0.003778767, 0.003778768] and [0.001403372, 0.001403373] THz to the 600 K area. These values are unchanged from revision 1, because $\Delta L$ vanishes at the corners. Together these points account for only about 6% of the increase from $H$ to $I$. This fraction concerns particular points on this grid, without assigning neighborhoods to tilt branches.

## 5. Transport and an all-energy comparison

I assume a dilute, nondegenerate parabolic band of mass $0.17 m_e$, a scalar dielectric response 5.964064, intraband long-range coupling, no Pauli blocking, and self-energy relaxation times. The linear spectrum is held fixed to isolate the nonlinear change. Take the harmonic $\Gamma$ submatrix for $z$ displacements, add $178.90167953492337\,u u^{\mathsf T}/5.964064$ with $u_i=Z_i/\sqrt{M_i}$ for those five coordinates, and diagonalize. For each bright longitudinal block use mass $178.90167953492337\|P_a u\|^2/(2 f_a)$ at $f_a$. This implements the mode polarity formula of Eq. (10) in the source. Omit translation and dark blocks as specified in §6. The three lines are near 0.56410, 1.02798, 3.93785 THz.

For either spectrum let $A_j$ be the weight in THz at positive $f_j$, $x=E/(k_BT)$, $y_j=b f_j$, $a_j=A_j n(y_j)$, $d_j=A_j(1+n(y_j))$. Define

$$
H(x)=\sum_j\left[
 a_j\operatorname{asinh}\sqrt{x/y_j}+
 d_j\mathbf1_{x>y_j}\operatorname{acosh}\sqrt{x/y_j}\right],
\qquad \Gamma(x)=U_T H(x)/\sqrt x. \tag{3}
$$

In this section $H(x)$ denotes the scaled rate, and a subscript identifies the spectrum. Use the continuous limit at $x=0$. I use $U_{600}=4.725829$ and $U_{300}=6.683331$ as fixed rounded rate units for ps$^{-1}$ per THz. These units cancel in every ratio and loss.

For derivation, the imaginary part in Eq. (4) of the source uses the distributional identity $-\operatorname{Im}(z+i0)^{-1}=\pi\delta(z)$. In final momentum coordinates the angular integral of the inverse squared momentum transfer is $2\pi\log((k+k')/|k-k'|)/(kk')$, by integrating over the cosine. The energy delta integrates $k'^2 dk'$ to $m^*k'/\hbar^2$. For absorption $k'/k=\sqrt{1+y/x}$ and the logarithm is $2\operatorname{asinh}\sqrt{x/y}$. For emission $k'/k=\sqrt{1-y/x}$ and it is $2\operatorname{acosh}\sqrt{x/y}$ above threshold. The remaining $1/k$ supplies $x^{-1/2}$. The dimensional factor with THz weights and ps rates is

$$
U_T=\frac{2}{\hbar}\frac{e^2}{4\pi\epsilon_0\epsilon_\infty^2}
\sqrt{\frac{2m^*}{\hbar}}\frac{2\pi}{\sqrt{k_BT/\hbar}},
$$

using SI inputs before the quoted rounding. The $10^{12}$ in the spectral measure cancels the rate conversion to ps$^{-1}$. This convention follows [the public mobility code, functions phi, tau_inv and tau2_inv](https://github.com/MHoutput/1e2ph-spectral/blob/ba2104c4d6752cde24538dbbca57f7d637df995f/mobility_plots.py).

With a Maxwell distribution, density of states proportional to $\sqrt{x}$ and angular mean squared velocity proportional to $x$, the mobility is proportional to $\int x^{3/2}e^{-x}/\Gamma(x)\,dx$. Consequently

$$
M(H)=\int_0^\infty \frac{x^2 e^{-x}}{H(x)}\,dx,\qquad
\mathrm{loss}=100\left(1-\frac{M(H_1+H_2)}{M(H_1)}\right). \tag{4}
$$

### A finite certificate on the unbounded energy axis

Each $H$ is increasing. On $[v,w]$ bound $H_F/H_{\rm cut}$ between $H_F(v)/H_{\rm cut}(w)$ and $H_F(w)/H_{\rm cut}(v)$, with interval endpoints rounded outward. The verifier covers $10^{-4}$ through 24 by contiguous intervals. Two estimates close the ends.

1. For $0\le x\le\eta=10^{-4}$ the bounds on $H/\sqrt x$ are
$$
\sum_j a_j/\sqrt{y_j+\eta}\quad\text{and}\quad
\sum_j(a_j+d_j\mathbf1_{y_j\le\eta})/\sqrt{y_j}.
$$
They follow from $t/\sqrt{1+t^2}\le\operatorname{asinh}t\le t$ by integration and $\operatorname{acosh}t\le t$ for $t\ge1$.
2. All $y_j<2$ by direct check. Above 24, twice the derivative of $H$ with respect to $\log x$ is
$$
\sum_j\left(\frac{a_j}{\sqrt{1+y_j/x}}+\frac{d_j}{\sqrt{1-y_j/x}}\right).
$$
It lies between $\sum_j(0.96a_j+d_j)$ and $\sum_j(a_j+1.05d_j)$ since $y_j/x<1/12$. A common ratio bound at 24 and on these derivatives persists on the entire tail by integration. Taking the outer bounds over all pieces proves the uniform estimate in §1.

For the mobility, integrate the numerator of (4) exactly on each interval by differencing $J(v)=(v^2+2v+2)e^{-v}$ at the endpoints. Divide this mass by the upper and lower bounds on $H$. For the omitted tail the upper bound is $J(24)/H(24)$. At the low end the first linear line alone has $a>1/2$ and $y<1/2$, giving $H_1\ge\sqrt x/2$ up to $\eta$, so the missing integral is less than $10^{-8}$. Both neglected portions have lower bound zero. The same estimates apply to the difference in mobilities. To tighten loss, bound its numerator directly using $H_2/[H_1(H_1+H_2)]$ in place of $1/H$ under the integral. This expression increases with $H_2$ and decreases with $H_1$. Intersect with the interval from the quotient in (4).

## 6. Arithmetic certificate

The proof uses finite-dimensional real and complex spectral theory, orthogonal diagonalization, polar decomposition of a nonsingular matrix, the variational eigenvalue perturbation inequality for Hermitian matrices, Hölder's inequality for traces, exact rational Gaussian elimination, elementary calculus including Taylor's theorem, and the distributional identity in §5. The perturbation inequality used below follows immediately from minimizing the maximum Rayleigh quotient on subspaces of each fixed dimension, since every unit-vector quotient changes by at most the operator norm of the perturbation. The physical formulas, empirical data, and approximations were specified separately. No statistical consistency or physical error estimate is assumed in the following arithmetic claims.

### Which matrix is certified?

`verify_all.py` uses integers with scale $S=10^{36}$. The finite matrices are defined by `mode_data` through `inputs`, `stiffness` and `oscillator`. In particular, the input decimals and the corner outer products are handled as integers. `rounddiv` uses nearest with ties away from zero. Matrix assembly uses the exact rational approximants below.

* Divide the projected corner sums by their permutation counts and round at scale $S$. The cosine table uses $1,\sqrt{2+\sqrt2}/2,\sqrt2/2,\sqrt{2-\sqrt2}/2,0$ with square roots truncated via integer square root at scale $S$. Round squared weights individually and round each interpolated sum once.
* For $r=|8q+8G|^2$, use the degree-40 exponential Taylor polynomial evaluated by descending Horner steps at $-1.3351413868608546\,r/4096$, then six squarings. Truncate downward at each scaled step, including the argument. This defines the damping factor in the finite model. Round the product with the directional fraction before the signed sum, then round the mass-scaled result. Square roots in the mass denominator are taken downward on the scaled integer masses as in `long_range`. Round the five components of $u$ and the added longitudinal outer product analogously.
* $\Delta L=L-JL$ uses the rounded $L$ and the interpolation rule above. The verifier checks $JL=L$ at all eight corners exactly. For $\lambda=n/m$ each entry of $\lambda\Delta L$ is rounded to nearest.
* The inverse covariances are exact rational inverses of the stored integer matrices: $N_h$ for each half with $C=N_h/10^{12}$, and $N_0+N_1$ with $C=(N_0+N_1)/(2\cdot10^{12})$. The verifier checks $NX=1$ exactly in rationals, then rounds $S\,C^{-1}$ to nearest. This changes each entry by at most $1/(2S)$ and the operator norm by at most $15/(2S)$.
* The diagnostic on-site term $T$ uses $\lfloor S\sqrt{M_{\kappa'}/M_\kappa}\rfloor$ and floor division. Its rounding changes the operator norm by less than $10^{-33}$.
* These definitions remove any dependence on a numerical library's trigonometric routines. They concern the chosen finite interpolant. There is no extrapolation to an infinite reciprocal sum.

### Spectral projectors

For an $n\le15$ matrix $M$, the integer Jacobi iterations are just a way to obtain witnesses $(V,\Lambda)$, with the vectors viewed as columns here. For each witness the verifier checks symmetry, $|\Lambda_{ii}|<10^4$, entrywise Gram defect at most $10^{-31}$ and entrywise residual $|MV-V\Lambda|\le10^{-29}$. Each operator norm is at most 15 times the entry bound. The singular values then give $\|V-Q\|_2\le1.5\,10^{-30}$ for its orthogonal polar factor $Q$. The residual equation and $\|V^{-1}\|\le(1-1.5\,10^{-30})^{-1/2}$ give $\|M\|_2<10001$. Hence

$$
\|M-Q\Lambda Q^{\mathsf T}\|_2
\le \|MV-V\Lambda\|_2+(\|M\|_2+\|\Lambda\|_2)\|Q-V\|_2
<4\,10^{-26}.
$$

Sorted eigenvalues differ by at most that much. The model coalesces consecutive eigenvalues with gaps below $10^{-10}$ in the diagonalized variable. The verifier requires each witness cluster to have total spread below $10^{-11}$ and separated cluster centers by more than $10^{-8}$ with the initial split made beyond $10^{-8}$. These tests suffice to identify exactly the same groups. A floor of the witness mean introduces less than $1/S$. Printed squared-frequency intervals use the margin $10^{-25}$, which covers these errors and the rounding of $\lambda\Delta L$ and $T$.

Let $V_a$ be the witness columns for one group and $P_a$ the corresponding true projector. Expand each residual in a true orthonormal eigenbasis. For each column $v_i$ the components outside the group have total Euclidean norm at most $\sqrt{15}\,10^{-29}/(9\,10^{-9})$ since every outside eigenvalue is at least $9\,10^{-9}$ away. Consequently $\|(1-P_a)V_a\|_F<1.7\,10^{-20}$. Replacing by $Q_a$ adds at most $\sqrt{15}\|V-Q\|_2$. For equal ranks, expanding the squared Frobenius norm of the projector difference gives $\|P_a-Q_aQ_a^{\mathsf T}\|_F^2=2\|(1-P_a)Q_a\|_F^2$. Thus

$$
\|P_a-V_aV_a^{\mathsf T}\|_2<10^{-19}.
$$

Each $B_d$ has checked Frobenius norm below 100. In a trace of the form (1), replace one projector at a time. Using $|\operatorname{tr} X|\le15\|X\|_2$, even a bound of 2 on each witness projector norm gives a total error below $2\,10^{-13}$ for all three fields combined. Each truncated matrix-vector product adds vector error at most $\sqrt{15}/S$, followed by exact integer dot products and a final scaled floor. With at most 675 squares, vectors of norm below 2, and matrix norms below 100, these rounding errors total less than $10^{-27}$. Thus `WERR` of $10^{-11}$ safely encloses $w$ before multiplicity.

### Frequencies

*Revision-1 path (`nodip`).* For projected variances the projector contribution to the error is below $15\cdot10001\cdot10^{-19}$, since the eigenvalue certificate is also applied to $C$. Rounding adds less than $10^{-32}$. The full covariance eigenvalues exceed 0.001, with only the eigenvalue error above, so inverse square roots are covered.

*Stiffness matrices (`full`, `0`, `1`, `half`, `plusL`).* The certificate is applied to $K$ directly. The checked eigenvalues exceed $10^{-3}$ THz². The eigenvalue error is below $4\,10^{-26}+1/S$ plus the rounding of $C^{-1}$ and $\lambda\Delta L$. So the square-root error is below $10^{-24}$ THz.

*Projected stiffness (`insert`, `diag`).* The verifier checks $\operatorname{tr}C<200$ THz$^{-2}$ and $\|\Delta L\|_F<100$ THz² on every star, $c_a>0.05$ and $d_a>10^{-3}$. By Hölder's inequality $|\operatorname{tr}((P_a-V_aV_a^{\mathsf T})X)|\le\|P_a-V_aV_a^{\mathsf T}\|_2\|X\|_{\rm tr}$. For $X=C$, $\|C\|_{\rm tr}=\operatorname{tr}C<200$. For $X=\Delta L$, $\|\Delta L\|_{\rm tr}\le\sqrt{15}\|\Delta L\|_F<400$. Including rounding, $c_a$ has error below $3\,10^{-17}$ and the dipole projection below $5\,10^{-17}$. Then $1/c_a$ has error below $1.3\,10^{-14}$, $d_a$ below $1.4\,10^{-14}$, and $f=\sqrt{d_a}$ below $2.3\,10^{-13}$ THz.

*Harmonic frequencies.* Retained harmonic squares are separated from the positive cutoffs and from zero.

It follows that `FERR` of $10^{-11}$ THz covers all the frequencies, including the truncated final square roots. In the longitudinal calculation translation is discarded below $10^{-6}$ THz$^2$ with negligible polarity. The code separates the other dark and bright lines by area (dark below $10^{-17}$, bright above $10^{-11}$ in the witness calculation). Equivalently take the three largest areas among the nontranslational modes. Since $\|u\|<1$ and the three bright frequencies exceed 0.5 THz, the same projector estimate bounds each bright area error by less than $10^{-11}$ THz. These bright-line choices define the fixed linear model.

### Positive arithmetic and integration

Frequencies, line weights and all rate coefficients are propagated by monotone endpoint operations. Use zero as the lower bound if a norm interval extends below zero. Distinct blocks are checked to have strictly separated frequency intervals. For bin $[0,t)$ include a whole weight in the lower bound only if the upper frequency is below $t$, and include it in the upper bound whenever the lower frequency is below $t$. Subtract cumulative intervals to obtain the band $[2,3)$. The independent total-weight identity in §2 must give overlapping intervals.

For $0\le z\le32$ bound $e^z$ by evaluating the order-40 polynomial at $z/32$ with outward division. The tail is less than $2/41!<1/S$, so one scaled unit added to the upper bound suffices before five outward squarings. Inverting the positive $e^y-1$ gives the Bose enclosure.

For (3), `table` bounds $\sinh^2(j/2048)$ using $(z+1/z-2)/4$ with $z=e^{2j/2048}$ propagated by outward multiplication. It rounds thresholds outward on scale $10^{15}$ and checks their monotonicity and sufficient range. Binary search for the last upper threshold at or below the rounded-down argument gives a lower bound on $\operatorname{asinh}\sqrt r$. The first lower threshold strictly above the rounded-up argument gives an upper bound. Apply the same construction to $\max(0,r-1)$ for the emission term, which is identically zero below threshold. The integrated tail function uses the same exponential enclosure. All printed decimal endpoints round outward.

These tests, followed by (1)–(4) and the finite energy-axis comparison, prove the stated intervals by integer evaluation. The final twelve mutations each first pass their invariant on the original data and must fail it on the changed data. The first nine test missing difference lines, ordered-pair counting, field scale, temperature, restoration, covariance normalization, the linear spectrum, rate order and misuse of the archive control. The last three test the dipole term. Replacing $F$ by the revision-1 fit drops the top frequency at $q=(0,0,1)/8$ below 3 THz. Replacing $\Delta L$ by $L$ lifts the lowest frequency there above 0.2 THz. Scaling $\Delta L$ by $5/4$ gives a negative eigenvalue at $(1,1,2)/8$.

## 7. Interpretation and unresolved part

**Separating mechanisms.** The area changes by about $+0.08952$ THz when completing the cutoff model ($I$). It changes by $-0.30123$ THz when fitting the retained frequencies as well (`diag`), and by $-0.01215$ THz when permitting the full stiffness matrix ($F$). The last change includes both new eigenvectors and the accompanying change in eigenvalues. At $x=1.5$ the corresponding rates follow approximately $140.84\to153.67\to64.55\to60.69$ ps$^{-1}$. Thus the dominant decrease on this grid already occurs while the harmonic projectors are fixed. The full difference-line area drops from about 0.18525 to 0.08286 THz. Low transfer energies matter strongly through the additional Bose factor in (3).

**Dipole weight.** At $x=1.5$ the rates for $\lambda=0,1/2,1$ are about 52.55, 54.23 and 60.69 ps$^{-1}$. The mobility losses are 9.682–9.828%, 9.957–10.107% and 11.007–11.171%. The all-energy ratio envelopes to $H$ are [0.3125, 0.4170], [0.3274, 0.4546] and [0.3736, 0.5154]. The decrease relative to $H$ holds at each certified weight. Its size grows with $\lambda$ on these three points. I do not claim monotonicity between them. Weights from 5/4 upward are excluded by the instability in §4.3.

**Sensitivity.** Repeating $F$ on the two time halves gives rates at $x=1.5$ within 62.07–62.09 and 59.74–59.76 ps$^{-1}$. Their all-energy ratio envelopes are [0.3845, 0.5590] and [0.3658, 0.5006]. The first upper bound exceeds that of the merged fit. This is a split-sample diagnostic. At 600 K the uniform upper bound on the full rate relative to the 0.05 THz control is 0.4232 and relative to the 0.2 THz control is 0.9403. Yet the 0.2 THz control has *less* area (about 0.30805 THz) than the full fit (about 0.33723 THz). On the $4^3$ subgrid the area increases by 18.66% relative to the 0.1 THz control, while the rate ratio stays below 0.9022 for all energies. This subgrid uses the same simulation and tests quadrature alone. Neither the two grids nor the time split provides a continuum error bar.

**Room-temperature control.** `REF` comes from [the public 32³ cutoff archive](https://github.com/MHoutput/1e2ph-spectral/blob/ba2104c4d6752cde24538dbbca57f7d637df995f/results/CsPbI3/super222_cutoff01/qmesh32_sigma0.025_a6.276_EDIFF1e-08_disp0.005_T300.npz) (SHA-256 `94ac8f31ddb187b7152771c0b1b8cc1ae8069a49f14d76f47b3cf6949a3d32f6`). Take `Tomega` rounded to $10^{-15}$ at $f_i=i/125$, $i=0,\ldots,1000$. Apply the positive-grid trapezoid rule on nodes 1 through 1000, with half weight at these two endpoints. The corresponding discrete measure in (3) gives a loss of 9.707–9.913%, close to the reported scale. The public script uses a Simpson integration after deleting the zero node. My control checks the scale with an explicitly specified positive rule.

There is a reason to keep the endpoint prescription explicit. The archive has $\mathcal T(0)\simeq0.000584035$. A smooth broadening that gives a strictly positive value there has **no finite continuum rate** in (3) if extrapolated all the way down to zero. Indeed for fixed $x>0$, the two inverse hyperbolic functions each equal $\tfrac12\log(4x/y)+O(y)$ as $y\downarrow0$, and $n(y)=1/y+O(1)$. With smooth density $T(f)$ the divergence in $H(x)$ from a lower cutoff $\delta$ has leading term $T(0)\log^2(1/\delta)/(2b)$. At $x=0$ absorption gives an integrand proportional to $f^{-3/2}$. This observation concerns a smoothed measure with nonzero intercept. It does not establish a divergence of the unsmeared physical crystal. The primary calculations integrate positive lines directly and avoid this extrapolation.

For a sensitivity test only, using 300 K populations and electron distribution with the **600 K fitted modes frozen** gives loss 6.188–6.323%. This compares with 13.336–13.612% for the matched $8^3$ harmonic control and 14.359–14.655% for insertion alone. Neither the frozen value nor its difference from the archive is an estimate with genuine 300 K renormalization. The $8^3$ harmonic control itself differs appreciably from the archive.

**Open gap.** The fit combines a separate short-range interatomic potential at a different volume with harmonic field data at 6.276 Å, identifying reduced wavevectors and normalized Cartesian coordinates. The long-range dipole term is added with the baseline's own construction and a chosen weight. The data do not determine that weight. An MD potential with explicit long-range electrostatics would test it directly. The fit assumes a static Gaussian description and then applies quantum populations to those modes. Thermal expansion in the coupling, dynamical self energies, lifetime broadening, changes of the linear channel and consistency of the vertex with the finite-temperature potential are outside this model. A quantitative material answer still needs temperature-matched cubic dynamics with long-range electrostatics, including a specified realization of the cubic phase near room temperature. It also needs sampling and wavevector convergence, particularly around the harmonic cutoff surface and near small splittings, and a comparison on the same footing to the reference transport calculation. The finite result supplies an explicit counterexample to inferring the net sign from positivity alone in a data-based CsPbI₃ calculation. It leaves the converged change to the reported room-temperature mobility unresolved.
