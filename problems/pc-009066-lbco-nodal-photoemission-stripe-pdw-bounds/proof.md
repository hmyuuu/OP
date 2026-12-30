# What the nodal spectra of one-eighth-doped LBCO can resolve

**PC-009066 (PC-9066) · Partial Result · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

A maximum below the Fermi level, a hole in the support of a spectral function, and a split pair of poles of an undamped Hamiltonian are three different observables. I give quantitative tests separating them using four published energy distribution curves (EDCs) in the layer-decoupled regime. Allowing a stated plot tolerance and up to 1.5 meV uncertainty in the energy origin, I find that the most nodal curve requires over 17% of the intensity at its central marker to originate inside ±20 meV for **any one Gaussian energy width**. A second test, using the positive-energy wing, excludes a 42 meV minimum damping rate at the nominal 18 meV Gaussian FWHM on every cut. This test allows arbitrary static folding, spin order and particle–hole asymmetry.

For a wider effective response I construct two period-eight Bogoliubov–de Gennes (BdG) models with the same incident spin and pair scattering amplitudes, satellite positions, total inner residue and first two bare moments at each cut. One has a zero-pole arc. The other has a projected cone with splitting set by the d-wave form factor. Both fit 140 marker heights to within 10 drawing units, about 3% of peak height. Even before energy convolution their occupied profiles differ by less than 7 units everywhere at these four momenta. These are deliberately flexible inverse constructions. They establish a conditional ambiguity and a constraint on the broadening prescription. They do not establish the microscopic origin of superconductivity in the material.

## 1. Experimental target and reproducible data reduction

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009066/) concerns the conflict between a reported displacement of order 20 meV and a gap rising from the diagonal. See the [PDW review, discussion of LBCO](https://arxiv.org/abs/1904.09687) and the [stripe survey, §6.4](https://arxiv.org/abs/2102.02257). Earlier calculations include a [full local DOS gap, Fig. 3 and text after Fig. 4](https://arxiv.org/pdf/1101.3402) and [spectral arcs and nodal d-wave behavior in modulated states](https://arxiv.org/abs/1811.10190). The [experimental paper, Figs. 1–4](https://arxiv.org/pdf/0812.3882) and its [published supplement, §§I, II and IV, Figs. S3–S6 and S9–S11](https://static-content.springer.com/esm/art%3A10.1038%2Fnphys1159/MediaObjects/41567_2009_BFnphys1159_MOESM6_ESM.pdf) are particularly important. They already discuss model dependence, background dependence, resolution, and a possible gapless alternative. The [journal record](https://www.nature.com/articles/nphys1159) links the supplement.

The proposed advances here are the support and damping inequalities applied to the actual unsymmetrized curves, and an explicit pair of constrained stripe Hamiltonians with finite-error spectral certificates for those same curves. I make no priority claim about Gaussian moments, inverse Jacobi matrices, the general idea of an arc, or the ambiguity of fitted gaps.

### Data contract

Use sample A, 55 eV, $21\pm2$ K. Use the first four cuts, where a peak or shoulder was used for the leading-edge analysis. The fourth is already sensitive to background. The paper's Fermi momenta come from momentum distribution curves (MDCs). The first lies slightly off the diagonal. In this note all energies, including thermal energies, are in meV. Positive energy is above the chemical potential.

The verifier uses **figure coordinates**. Raw counts were unavailable. To audit the transcription, use the publisher supplement above, 2,320,311 bytes, SHA-256
`82d8a59a7aa9d6a5e83d805f144b866f26ca9cb34a4659d2d68727bc1a6abd81`. In this copy Fig. S4 is PDF object 78, referenced as Im4. Inflate its Flate stream. Work before applying the outer scale. In S4a read the circles in the left panel, $x<1050$, each a move followed by four cubic segments. The first cubic ends at the horizontal center, the move gives the vertical center. Group the four lowest traces by their right-hand plateaus, in increasing order of plateau height. The zero and −100 ticks have abscissae 801.449 and 397.555. Use
$$
 w=100(x-801.449)/403.894,\qquad
 Y_j(w)=y-\operatorname{mean}(\text{last four ordinates on trace }j).
$$
Keep every marker with $-55\le w<49$, in increasing energy. This yields 35 per curve. MARKERS in the script gives $1000(x,y)$. For Fig. S4b take the first four blue diamonds, with centers in DIAMONDS in hundredths of a drawing unit. Use $d=(x-1338.91)/(1977.54-1338.91)$ and relative leading-edge gap $15(y-y_1)/(4133.88-3755.00)$. The latter removes the common reference. The actual paper also used reference cuts and other background treatments.

| Cut | $d=(\cos k_x-\cos k_y)/2$ from S4b | Relative leading edge | Highest S4a marker in window | Assigned $d_j$ |
|---|---:|---:|---:|---:|
| e1 | 0.0437 | 0 | −15.21 | .044 |
| e2 | 0.1995 | 1.22 | −24.47 | .200 |
| e3 | 0.3520 | 2.15 | −23.91 | .352 |
| e4 | 0.4964 | 3.80 | −32.90 | .496 |

Take a deterministic tolerance $|I_j(w)-Y_j(w)|\le10$ **per plotted point** after the above constant removal. This is an analysis choice, roughly 2.6–2.9% of the peak heights. There are no count errors or covariance estimates here to justify a confidence level. No horizontal adjustment of individual markers is made. Allow an energy calibration offset $|\delta|\le1.5$ per cut, so the true analyzer coordinate is $w+\delta$. This range uses the scale of the reference uncertainty in §IIB as a sensitivity range. The tolerance must cover the residual baseline, graph errors and all other additive effects for the claims to apply. Counts from an energy-dependent background that passes through the same response may instead enter the positive spectrum. Then the weight statements include that background. The results are conditional even if plot errors themselves are small.

## 2. An energy-support test that can dispense with a width calibration

Write $G_\sigma$ for a unit-area centered Gaussian of standard deviation $\sigma>0$. Allow any positive incident measure $P$, including occupancy, momentum averaging, matrix elements, domains and physical damping. Assume
$$
 I(w)=\int G_\sigma(w+\delta-E)\,dP(E).
$$
Only the relevant convolutions need to be finite. At a central point $c$ define a probability measure by normalizing the integrand there. With $X=E-c-\delta$, its exponential moments satisfy
$$
 {\mathbb E}_c e^{uX/\sigma^2}
 = e^{u^2/(2\sigma^2)} I(c+u)/I(c).
 \tag{1}
$$
This follows by expanding the square. The probability describes which energies contribute to the observed photoelectron signal at the central marker. It is neither an integrated density of states nor a superconducting volume fraction.

**Sharp three-point support criterion.** For exact points at $c,c\pm h$, put $M_\pm=e^{h^2/(2\sigma^2)}I(c\pm h)/I(c)$. For a given width, a positive measure avoiding $|X|<b$ exists for this triplet exactly when
$$
 M_+M_-\ge1,\qquad (M_++M_-)/2\ge\cosh(hb/\sigma^2).
 \tag{2}
$$
Necessity follows from Cauchy–Schwarz and monotonicity of cosh. For sufficiency choose $v=\operatorname{arcosh}((M_++M_-)/2)$. Put the central probability on $X=\pm v\sigma^2/h$ with difference of weights $(M_+-M_-)/(2\sinh v)$. The product condition puts this difference in $[-1,1]$. For $v=0$ use a single atom at zero. Divide by the central Gaussian factor and multiply by the central intensity to recover $P$. Thus (2) loses nothing for these three data alone. Other pixels may strengthen the test.

**Unequal spacings, tolerances and contamination.** For markers $c-a,c,c+b$ put $h=\min(a,b), H=\max(a,b)$. Bound the left and right ratios from above by $R_-,R_+$ using the upper side heights and the lower center. Define
$$
 A=1+(R_- -1)h/a,\quad B=1+(R_+-1)h/b,\quad
 m=(A+B)/2,\quad t=hH/(2\sigma^2).
$$
By concavity of fractional powers in (1), followed by their tangent at 1,
${\mathbb E}_c e^{-hX/\sigma^2}\le A e^t$, and the other sign is bounded by $B e^t$. Hence $AB e^{2t}\ge1$ and ${\mathbb E}_c\cosh(hX/\sigma^2)\le m e^t$. Put $p_*=\Pr_c(|E|<20)$, $n=2(18.5-|c|)/H$. Outside that interval $|X|\ge18.5-|c|$. Consequently
$$
 p_*+(1-p_*)\cosh(nt)\le m e^t.                         \tag{3}
$$
For any lower bound $t_0>0$ on $t$, certify $p_*>p$ by the two strict tests
$$
 (1-p)\cosh(nt_0)+p>m e^{t_0},\quad
 (1-p)[(n-1)e^{nt_0}-(n+1)e^{-nt_0}]>2p .
$$
Indeed the first left side divided by $e^t$ is increasing from $t_0$ onward by the second inequality and $n>1$. This covers a continuum of possible widths.

Use zero-based marker 18 as center, with offsets 6, 5, 5, 6 respectively on the four cuts. For e1, $AB e^{2(0.627)}<1$ even after the tolerances, so take $t_0=0.627$ without a resolution specification. **More than 17%** of that central signal must originate in $(-20,20)$. If an upper bound $s$ on the standard deviation is available, use $t_0=hH/(2s^2)$.

| Width assumption | e1 | e2 | e3 | e4 |
|---|---:|---:|---:|---:|
| $\sigma\le10.65$ | >62% | >57% | >53% | >42% |
| $\sigma\le7.7$ | >88% | >85% | >85% | >83% |

In particular, a component with a **hard** 20 meV half-gap can account for less than 12% of e1 at this marker in the narrower case. If all signal inside the gap is assigned to minority regions or background, they have to supply the complementary fraction of that intensity. A damped pole centered at −20 can easily have weight inside this interval. These bounds do not exclude such a pole, a small gap, or a gap at one precise momentum filled by adjacent momenta. An unknown mixture of different instrumental widths is outside the single-Gaussian theorem.

## 3. A positive-wing obstruction for strongly damped static stripes

The supplement reports typical energy resolution 18 at 55 eV and uses a linewidth parameter 42 in simulating the near-node spectrum. Consider the specific prescription of applying a constant retarded broadening to a static folded Hamiltonian. Neither the experimental linewidth parameter in all its self-energy models nor a measured EDC width is automatically this broadening.

**Theorem.** Under the data contract, for a Gaussian with $0<\sigma\le7.7$ and thermal energy $0<\theta=k_BT\le2$, *none* of the four curves can be obtained with a positive incident spectral density $A_0(x)$ satisfying
$$
 A_0(x)e^{-x/42}\text{ nonincreasing},\qquad
 I(w)=\int G_\sigma(w+\delta-x) f_\theta(x) A_0(x)\,dx,\quad
 f_\theta(x)=(1+e^{x/\theta})^{-1}.                         \tag{4}
$$
This range includes treating the stated 18 as Gaussian FWHM. The condition concerns an **upward logarithmic slope**. Every positive sum of Lorentzians of half-widths at least 42 satisfies it since $2|x-E|/((x-E)^2+\gamma^2)\le1/\gamma$. Static stripe amplitudes can be arbitrarily large. Positive energy-independent momentum and domain averages preserve the condition. A constant spectral background before occupation is allowed.

It also covers a noncommuting constant damping matrix $D\ge42\,\mathbf1$ in $R=(x-H+iD)^{-1}$ for Hermitian $H$. For a photoemission vector $v$, $-\Im v^\dagger Rv=\|D^{1/2}Rv\|^2$. With $u=D^{1/2}Rv$, differentiation gives $A_0'=-2\Re u^\dagger D^{1/2}RD^{-1/2}u$ up to a common normalization. The latter matrix is $(K+i)^{-1}D^{-1}$ with $K=D^{-1/2}(x-H)D^{-1/2}$ Hermitian. The spectrum of $(K+i)^{-1}$ lies on the circle of radius $1/2$ centered at $-i/2$. The center term times $D^{-1}$ has zero Hermitian part. Thus $|A_0'|\le\|D^{-1}\| A_0$, as required.

**Proof of the obstruction.** For $r>l$, normalize the integrand at $l$ with $A_0$ replaced by $e^{x/42}$. The ratio of the two shifted Gaussian kernels is increasing in $x$. Multiplying this probability by the decreasing relative weight in (4) and renormalizing can only lower the mean of the ratio. This follows by integrating the product of opposite-signed differences over two independent draws. Completing a square gives
$$
 \frac{I(r)}{I(l)}
 \le e^{(r-l)/42}
 \frac{F_{\sigma,\theta}(r+\delta+\sigma^2/42)}
      {F_{\sigma,\theta}(l+\delta+\sigma^2/42)},\qquad
 F_{\sigma,\theta}=G_\sigma*f_\theta.                       \tag{5}
$$
The right side is largest at $\delta=-1.5$. To see this, write $F(x+r-l)/F(x)$ as the average of $f_\theta(z+r-l)/f_\theta(z)$ with weight $G_\sigma(z-x) f_\theta(z)$. This ratio decreases with $z$, and increasing $x$ tilts the probability by an increasing exponential.

For positive argument $F$ increases with each width $\sigma,\theta$. It is the upper tail of the sum of independent centered normal and logistic variables of those scales. Conditional on either standardized draw, the probability of landing in a fixed symmetric interval decreases as its shift grows in magnitude, since the other density is symmetric and unimodal. This proves the claim by symmetry. For a strip $a\le\sigma\le b$ we may therefore bound the numerator by $F_{b,2}(r-1.5+a^2/42)$. A denominator lower bound is
$$
 \tfrac12-0.4\max(0,(l-1.5+b^2/42)/b).
$$
For positive argument, decrease the logistic scale to zero and use the maximum standard normal density. The standardized argument increases with $\sigma$ because $l<1.5$. For nonpositive argument use symmetry.

The verifier uses the strips listed in wing, marker 18 for $l$, and markers 23, 24, 24, 23 respectively for $r$. The data lower bound is $(Y(r)-10)/(Y(l)+10)$. Values are rounded outward.

| Cut | $l$ | $r$ | Data lower | Theory upper |
|---|---:|---:|---:|---:|
| e1 | −0.327 | 14.553 | 0.14176 | 0.12762 |
| e2 | −0.607 | 17.642 | 0.06367 | 0.06135 |
| e3 | −0.047 | 17.922 | 0.07119 | 0.05630 |
| e4 | 0.233 | 15.115 | 0.11493 | 0.11267 |

The inequalities are strict but the e2 and e4 margins are small. A positive-side background error, non-Gaussian tails, or extra broadening can change the answer. So can a self-energy with energy structure, for example the gap-dependent phenomenological forms in the supplement. The common damping prescription is the specific target of this theorem.

## 4. Two constructive witnesses with a wider response

Take $\sigma=10.65$ (Gaussian FWHM approximately 25.08), $\theta=1.81,\ \delta=+0.8,\ \gamma=42$ for all four cuts. **The effective width is fitted.** It would require an extra independent Gaussian standard deviation of about 7.4 if combined in quadrature with an 18 FWHM Gaussian. Its presence is unverified. The calculation deliberately tests sensitivity to resolution. Ordinary momentum averaging of constant-width poles cannot evade §3 at the narrower setting.

At each cut let $(E_\nu,v_\nu)$ be the following undamped spectral atoms, with $v_\nu>0$. The intrinsic damped spectral function and the ordinate prediction are
$$
 \begin{split}
 J_j(x)&=\sum_\nu v_\nu\frac{\gamma^2}{(x-E_\nu)^2+\gamma^2},\\
 A_j(x)&=J_j(x)/(720\pi\gamma),\\
 I_j(w)&=\int G_\sigma(w+\delta-x) f_\theta(x)J_j(x)\,dx .
 \end{split}                                                 \tag{6}
$$
Thus $\int A_j=1$, and a single ordinate conversion is used throughout. The moments below refer to the undamped atomic distribution. A Lorentzian itself has no finite variance.

The **arc** model has an atom of weight $W_j$ at zero. The **split** model divides the same weight equally between $\pm 22.5d_j$. Its positive pole energies are $0.99,4.50,7.92,11.16$, of the scale of the initial gap slope in the [main Fig. 3b](https://arxiv.org/pdf/0812.3882). The slope is imposed. Neither construction uses a uniform pair field.

| Cut | $W_j$ | Six other energies shared by the models |
|---|---:|---|
| e1 | 200 | −290, −85, −80, 25, 120, 285 |
| e2 | 390 | −155, −80, −75, 35, 130, 280 |
| e3 | 270 | −105, −75, −50, 35, 110, 155 |
| e4 | 130 | −82, −30, −22, 96, 122, 212 |

For each variant the first three satellite weights are given below in units of $10^{-5}$. Determine the other three from the nonsingular Vandermonde system
$$
 \sum v_\nu=720,\qquad \sum E_\nu v_\nu=0,\qquad
 \sum E_\nu^2 v_\nu=720\cdot75^2 .                          \tag{7}
$$

| Cut | Arc, first three integers | Split, first three integers |
|---|---|---|
| e1 | 1754224, 8290751, 3303396 | 1757463, 8239239, 3342278 |
| e2 | 1317687, 17793276, 400000 | 1640430, 16888696, 400000 |
| e3 | 11528244, 1437151, 14118000 | 12058985, 400000, 13775533 |
| e4 | 21099988, 15638065, 1538901 | 21362771, 10373629, 6815690 |

I searched over widths, offsets, satellite grids and weights using approximate convolution and linear minimax fits at fixed energies, then rationalized the witnesses. Energies and separate satellite weights had considerable freedom, including on the poorly observed unoccupied side. The plot tolerance, checks on individual markers, and model parameters were chosen with access to the curves. This is an existence and separation experiment. There is no blind prediction or claim of best fit.

### Verified line shapes

| Cut | Arc maximum absolute residual ≤ | Split maximum absolute residual ≤ | Both occupied maxima on 2 meV grid | Both half-height crossings |
|---|---:|---:|---:|---:|
| e1 | 9.576 | 9.582 | −18 | [2.0, 2.3] |
| e2 | 8.621 | 8.666 | −20 | [1.1, 1.4] |
| e3 | 9.604 | 9.408 | −24 | [0.0, 0.3] |
| e4 | 9.739 | 9.534 | −32 | [−1.6, −1.3] |

The maximum uses $-40,-38,\ldots,0$. The half-height brackets use half **that grid maximum**, with strict opposite signs at their ends. They certify a crossing by continuity. The implied shifts from e1 are in [0.6,1.2], [1.7,2.3], [3.3,3.9]. The observed e2 shift is just above the first bracket. This diagnostic uses a different peak convention from the paper. I have not repeated its phenomenological gap fits. In particular the two variants need not give equal fitted gaps. Equation (6) gives a broad displaced occupied maximum even with a zero pole. It does not identify the maximum of the unoccupied-plus-occupied $A_j$ with the EDC peak.

### Uniform bound over energy and a way to separate these examples

For any $0<\theta\le2$, each cut satisfies
$$
 \sup_{x\in\mathbb R} f_\theta(x)
 |J_{j,\rm arc}(x)-J_{j,\rm split}(x)| < 7 .               \tag{8}
$$
This survives any common nonnegative normalized energy convolution or bin average, even a perfect energy measurement. The contrast is finite. At the 140 marker locations under (6) the maximum disagreement is below 3.68. This permits common data within a deterministic error radius but does not rule out statistical discrimination with sufficient counts.

To prove (8), the absolute second derivative of a unit-height Lorentzian is at most $2/\gamma^2$. For the difference $D_J$, use $4\cdot720/\gamma^2$. Check integer energies on $[-1000,0]$ and $[0,14]$ and add one eighth of this bound by the linear interpolation remainder. Multiply the latter interval's result by $1/2$. Below −1000 all poles are at least 700 away and positivity bounds the difference by the larger total profile bound. Above 14 use $720/(1+e^7)$. The respective all-energy bounds by cut are $2.583,6.906,6.320,3.095$.

A test of the mechanism is the response to changing the **intrinsic** damping. Keeping the residues and pole positions fixed, the following values of $\pi\gamma A_j(0)$ follow by rational substitution. This conditional prediction leaves open whether samples could reach that linewidth.

| Cut | Arc, 42 | Split, 42 | Arc, 5 | Split, 5 |
|---|---:|---:|---:|---:|
| e1 | .686 | .685 | .298 | .287 |
| e2 | .634 | .635 | .544 | .302 |
| e3 | .516 | .516 | .378 | .110 |
| e4 | .442 | .439 | .189 | .040 |

At e3 the normalized zero-energy signal differs by more than a factor of three at 5. A resolution sweep at fixed sample damping and a sample-linewidth sweep probe different quantities.

## 5. Lifting the witnesses to stripe Hamiltonians

This step restricts the momentum transfers. It is essential because an arbitrary positive fit to a single diagonal Green function by itself says little about pairing. Here the stripe form factors may be general real, smooth momentum functions, including spin-dependent bond scattering. The construction does not impose an onsite-only exchange potential or nearest-neighbor-only pairing.

### Fold and sector

Take lattice constant one and label momenta by $k+(n\pi/4,m\pi)$, $n\in\mathbb Z_8,\ m\in\mathbb Z_2$. Use up electrons and down holes, the latter at the negatives of these momenta. With real, inversion-related coefficients choose the 32-dimensional singlet block
$$
 {\cal H}=\begin{pmatrix} C+M & P\\ P&-C+M\end{pmatrix}.
$$
Here $C$ is diagonal, $M$ real symmetric with transfers $\pm(3,1)$, $P$ real symmetric with transfers $\pm(1,0)$ in index units. The hole sign of $M$ is positive because the field changes sign between spins. The spin transfers are $(\pi\pm\pi/4,\pi)$ modulo the lattice, the antiphase antiferromagnetic pattern. Pair center-of-mass momenta are $\pm(\pi/4,0)$. A translation by four along $x$ reverses the pair field. No zero-momentum component is present. The other spin block gives the same electron spectrum by translation in $y$ and a spin convention for the hole sign.

With Nambu bit $t=0,1$ the parity of $n+m+t$ is conserved. In the even sector there is exactly one vertex at each index $(n,m)$. Thus all 16 diagonal numbers are freely selectable by $C$, with the hole sign included. A spin link in this sector fixes its companion in the other sector. A pair link $e_i\leftrightarrow h_j$ fixes $e_j\leftrightarrow h_i$ there. There is no second constraint inside the chosen sector. More explicitly, with $R_{nm}=(-1)^m$, $\tau_y R$ anticommutes with ${\cal H}$ and exchanges the sectors. The hole at the root index is in the opposite sector. A simple eigenvalue in the measured sector with nonzero normal velocity at zero energy persists on a curve. Indeed the characteristic polynomial has nonzero energy derivative at that root, giving a smooth local eigenvalue, and the implicit function theorem applied to the eigenvalue gives the curve. A nonzero root residue persists locally by continuity of its spectral projector. An isolated linear cone in the same sector requires a degeneracy, since a differentiable simple eigenvalue with an isolated zero in two dimensions has zero gradient. A partner in the other sector alone cannot mix with it. This distinction explains the extra state used below.

### Two chains and a root

For each normalized measure $v_\nu/720$ with $N=7$ or 8 distinct energies, orthonormalize $1,E,\ldots,E^{N-1}$ in this discrete measure. Multiplication by $E$ is symmetric and tridiagonal by degree and orthogonality. Use positive leading coefficients. Its Jacobi matrix has the desired measure at the first basis vector by construction. Call the first diagonal $\alpha_0$, the first link $\beta_1$ and the remaining principal matrix $T$. Equation (7) gives $\alpha_0=0,\ \beta_1=75$. All links are positive, since a smaller-degree nonzero polynomial cannot vanish at all $N$ atoms.

Install the root $e_{0,0}$ and two copies of $T$. For $i=0,\dots,N-2$, in chain order use
$$
 e_{3(i+1),\,i+1}, \qquad h_{1+3i,\,i}
$$
with indices reduced as above. Each chain has distinct vertices since 3 is a unit modulo 8. All internal links are magnetic. Join the root to the first electron by $M=60$ and to the first hole by $P=45$. Set other links to zero inside this sector and give unused sites, for example, diagonal 400. These are large amplitudes relative to the inner splittings and treated exactly. The spin amplitude measures hybridization in the model. There is no inferred conversion from a neutron moment.

Rotate the two copies with bright coefficients $(4/5,3/5)$ and orthogonal dark coefficients $(-3/5,4/5)$. Only the bright chain couples to the root, with link 75. The root resolvent is exactly the specified Jacobi resolvent. Equivalently,
$$
 G_{00}(z)^{-1}=z-\alpha_0-(60^2+45^2)\,[(z-T)^{-1}]_{11}.
 \tag{9}
$$
Evaluating at $z=x+i\gamma$ proves (6). A dark chain can carry other excitations, so the projected splitting does not imply a full gap of the crystal. In this construction the root spectrum depends on the sum of the squared couplings. It cannot measure their ratio. In particular the assembly is deliberately favorable to non-identification.

There is a further check accessible in principle through the folded momenta. Let $\rho_e,\rho_h$ denote the undamped diagonal measures of the first electron and first hole of the two arms, respectively. The hole corresponds to reflected energy at the negative of $k+(\pi/4,0)$ in the opposite spin spectrum. For the bright first site the eigenvalue equation at the root gives $d\rho_{\rm bright}=(E-\alpha_0)^2 d\rho_0/75^2$. Eliminating the dark copy yields
$$
 16\,d\rho_e-9\,d\rho_h
 =7 (E-\alpha_0)^2\,d\rho_0/75^2 .                        \tag{10}
$$
This uses $16^2-9^2=175$ and the squared rotation entries $16/25,9/25$. Convolve the entire right side when testing broadened spectra. Replacing $E^2$ inside the integral by the square of the detector coordinate would give an erroneous test. Matrix elements, energy reflection and occupation must be treated explicitly. Equation (10) is specific to the paired copies of the chain.

### Consistent momentum dependence

Here is one extension showing the examples can live on a single layer each. It also specifies precisely the senses of arc and cone. Use local coordinates $d=(\cos k_x-\cos k_y)/2$, $q=500[0.30-(\cos k_x+\cos k_y)/2]$ in the first quadrant. The contour $q=0$ is illustrative. The four $d_j$ reproduce the measured form factors to 0.001. No claim is made about their full MDC dispersions or absolute momenta.

Use the segment $-0.01\le d\le0.50,\ q=0$. Its folded images and their inverted copies are disjoint except for the identity. Along the segment $k_y$ is strictly increasing, with range shorter than $\pi$, ruling out ordinary coincidences. An inversion coincidence requires the two $k_y$'s to sum to $\pi$, hence $d+d'=0.60$. Then $d,d'\in[.10,.50]$. The two $x$ cosines lie in $[.4,.8]$ with sum 1.2 and sum of squares at most .8. Thus the two $k_x$'s sum to strictly between $\pi/2$ and $3\pi/4$, excluding any multiple of $\pi/4$. Compactness permits a small open strip and collar. This argument allows smooth independent assignments before extending by folding and inversion.

Interpolate each ordered satellite energy and each weight as a function of $d$ between adjacent cuts with the same smooth monotone step, constant outside the outer cuts. For example take $b(x)=\exp(-1/x)$ for $x>0$, zero otherwise, and $b(x)/(b(x)+b(1-x))$ on the rescaled interval. Order, positivity, normalization and satellite separation from the central block persist. In the arc case use the central energy $q$. In the split case replace the central pair by the two-dimensional block
$$
 \begin{pmatrix}q&22.5d\\22.5d&-q\end{pmatrix}
$$
sampled through its first vector with total weight $W(d)$. These auxiliary blocks describe target measures only. Pairing in the physical matrix still uses exclusively the specified nonzero transfers. Apply the Jacobi construction pointwise, now taking the actual $\alpha_0,\beta_1$ of the target and root links $4\beta_1/5,3\beta_1/5$. They equal 60 and 45 at the measured cuts. For the arc there is one bright pole dispersing through zero along $q=0$. In the split model the central energies are $\pm\sqrt{q^2+(22.5d)^2}$. On the diagonal one residue can vanish. Both poles have nonzero residue for $d\ne0$.

For smoothness through $d=0$, the split measure has seven distinct bright atoms there for small $q$. Its moments are smooth by the block representation. Through degree six all monic orthogonal polynomial norms are positive. The seven-by-seven leading recurrence thus remains smooth. The determinant of the order-eight moment Gram matrix is the product of normalized weights times the squared Vandermonde, by direct factorization. The two central weights contribute a product $(W/720)^2(22.5d)^2/[4(q^2+(22.5d)^2)]$, and their squared separation cancels the denominator apart from the factor $(22.5d)^2$. All remaining factors together extend smoothly and positively, since for each satellite $E$ the paired separation product is $[E^2-q^2-(22.5d)^2]^2$. Consequently the final squared Jacobi link is $d^2$ times a smooth positive function, using the ratio of consecutive monic norms. Choose its signed square root proportional to $d$ and obtain the last diagonal by the trace. This is a smooth extension including the extra dark state. It requires tuning. No symmetry protection of the cone against arbitrary changes of the stripe profiles is claimed.

Populate the complementary sector as above. Relabel translated patches and invert to impose real singlet and real normal matrix elements. Smooth cutoffs in the collars connect these entries to any compatible background, e.g. diagonal dispersion, constant spin-transfer amplitude, and real bond PDW satisfying the same transfer rules. Fourier inversion gives generally long-range bond kernels. The underlying doubled spin pattern and the pair sign reversal are exact. Simplicity or locality of the real-space form factors is **not** a result.

Even the scalar density constraint can be imposed on such an extension. Take the strip and its finitely many copies to occupy less than one tenth of the zone, including their collars. Vary a normal diagonal shift outside those patches, tapered smoothly to zero at the protected strip. In the rest of the zone let the shift tend to either infinity with bounded other matrix entries. The electron occupation per spin tends to zero or one there by spectral separation of the electron and hole blocks. At positive temperature the integrated occupation is continuous, by continuous finite-dimensional functional calculus and bounded convergence. The same argument works for the Fermi function convolved with fixed Lorentzian damping, which still has limits zero and one. Therefore the spin-summed density crosses $7/8$, without changing the four cuts. This formal freedom illustrates how little a scalar filling alone constrains the inverse problem. It does not supply a realistic global Fermi surface.

## 6. Numerical certificate and error budget

Run the supplied verifier with Python 3 and the command in README.md. It reads no data files, uses no network, imports only the standard library, and uses integer and rational arithmetic throughout. The figures, physical model class and error contract require human audit. The script certifies the finite instances. The continuum, moment and symmetry arguments are given above.

**Algebra.** The script reconstructs the remaining weights by applying the residual moment functional to the three Lagrange polynomials. It computes the Jacobi recurrence with monic polynomials and squared links, checks the sector walks and termination, and evaluates the continued fraction against the independent atom sum at $2N$ distinct real arguments beyond the support. After cross multiplication the discrepancy polynomial has degree at most $2N-1$. This last test alone would imply identity. All three-point and wing tests use the actual rational tick conversion. Exponentials in the small positive interval tests use the degree-60 Taylor sum with twice the first omitted term as upper remainder for arguments in $[0,10]$, by geometric comparison.

**Arithmetic in quadrature.** The fixed-point scale is $U=10^{30}$. To compute $e^{-x}$, $x\ge0$, set it to zero for $x\ge48$, with error below $10^{-20}$. Otherwise reduce by 4096, round down, apply the degree-nine alternating exponential polynomial by nested multiplication and square twelve times. The reduced argument is below $1/80$. The Taylor error is at most $(1/80)^{10}/10!$. Input and nine nested truncations cost less than $20/U$ before squaring. Each squaring on $[0,1]$ at most doubles the error and adds $1/U$. Thus the final error is below $10^{-19}$. The two rational formulas for the logistic function have Lipschitz constant at most one on the reduced exponential interval, with at most one further unit of last-place error. The constant approximating $1/\sqrt{2\pi}$ is enclosed to $10^{-20}$ using Machin's identity $\pi/4=4\arctan(1/5)-\arctan(1/239)$ and the alternating series. The identity follows from the tangent addition formula. Fixed-point Lorentzian weights and evaluations lose at most $2/U$ each per atom. Even using $10^{-17}$ error per normalized factor, the nonnegative Simpson sums over length at most 320 with spectral height at most 720 accumulate less than $10^{-9}$ arithmetic error. Weighted sums are formed as integers before rational division.

**Truncation and discretization.** We use the usual composite Simpson bound $(b-a)h^4\sup|f^{(4)}|/180$ for even subdivisions and Cauchy's derivative estimate on complex discs. These standard calculus results and the spectral theorem for finite Hermitian matrices are external mathematical tools. No specialized many-body theorem is assumed.

* For (6) integrate on $[-160,160]$, step $1/8$. Centers have absolute value at most 56, $7.5\le\sigma\le11$. Tails cost less than $720\cdot2e^{-32}$ by the normal tail bound outside eight standard deviations. On complex discs of radius 2.8 the logistic factor has modulus at most one because $2.8/1.81<\pi/2$. The Lorentzians are bounded by $(42/(42-2.8))^2$ by factoring the denominator. The normalized Gaussian modulus is below 0.058 by the bound $0.4\exp(2.8^2/(2\cdot7.5^2))/7.5$. The fourth derivative is bounded by
  $24\cdot720\cdot0.058(42/39.2)^2/2.8^4<19$.
  Simpson error is below 0.0083. Including tails and rounding, use **0.01** on every computed intensity.
* For the numerator in (5), standardize the normal and integrate on $[-8,8]$ with step $1/64$. On discs of radius $1/3$, the standard normal density has modulus below 0.43, and the logistic factor at scale 2 has modulus at most one since $7.7/6<\pi/2$. The fourth derivative bound is $24\cdot0.43\cdot81<836$. Simpson error is less than $4.5\cdot10^{-6}$, tails less than $2e^{-32}$. The script adds $1/150000$ to the numerator integral before forming the ratio.

The peak grid uses interval comparisons with twice the ordinate allowance. Negative controls change the magnetic link, pairing transfer, positivity, a satellite energy, the spectral branch, the occupation factor, energy width, energy offset, and an asserted uncalibrated lower bound. They must trigger explicit failures, including when Python assertions are disabled. The last control checks failure of the stated certificate, without claiming the best possible bound has been found.

## 7. Interpretation and limits

The displacement near −20 by itself is weak evidence for a 20 meV hard gap. The positive wing provides a separate, restrictive test of any static calculation that inputs the observed broadness as a damping floor on every folded state. A change in the assumed energy response can move that class from excluded to feasible under the same tolerance. In the feasible example, the two occupied spectra are close even with perfect energy resolution, while their underlying zero-energy poles differ qualitatively. Both statements matter for interpreting recovery of a near-nodal gap from a broadened EDC.

The most useful immediate experimental input would be a contemporaneous reference edge with the response tails, energy origin, unshifted counts and background estimates for these cuts. Inequality (5) can then be evaluated with measured uncertainties. MDC widths and folded intensities on both sides of a crossing would test the freedom used in §5. A physical fit should also reproduce the full momentum dependence and antinode, incorporate angular resolution, matrix elements and rotated layers, and constrain the magnetic and pair fields independently.

This work does not infer that the effective width was 10.65, that the 42 parameter is an actual minimum decay rate, or that the flexible Hamiltonians are energetically favored. The constructive comparisons evaluate selected momenta without angular convolution. They omit an independently measured charge modulation, calibrated spin moment, microscopic damping, interlayer dynamics and phase fluctuations. The pair form factors are engineered, and the splitting is an input. The antinodal gap, sample fractions, actual node topology and origin of layer decoupling remain open. The conditional exclusions and explicit near-nodal ambiguity constitute the partial result.
