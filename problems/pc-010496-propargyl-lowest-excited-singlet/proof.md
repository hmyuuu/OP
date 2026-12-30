# A triplet reference for locating the dark singlet of propargyl

**PC-010496 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. What is being compared

Use $z$ along the carbon chain and the $yz$ molecular plane. Let $N$ be the neutral doublet, $X$ the closed-shell cation, $T$ the cationic $^3A_2$, $S$ the $^1A_2$ of interest, and $U$ the nearby $^3A_1$. The letter $U$ is just a state identifier here. In particular, an optical band called A in some of this literature is a higher $^1A_1$. The $A_2$ transition from $X$ is electric-dipole forbidden in $C_{2v}$ at fixed symmetric geometry. The photoelectron can carry symmetry, so this optical selection rule does not remove the $S$ origin in photoionization.

The experimental inputs are deliberately sparse.

* The [2018 mass-selected work](https://doi.org/10.1039/C8CP00510A) is the source of the assignment. The [2019 comparison, p. 1525, end of §3.A and note 39](https://cosmicchemist.com/wp-content/uploads/2019/03/acs.jpca_.8b11809.pdf) explicitly gives 1.809 and 2.683 eV for propargyl $T$ and $S$ above $X$ and explains the labels. These are the *assigned term values* used here. They are not independently extracted line centroids. The original intensity trace in the relevant range was unavailable to this analysis.
* Use [PFI-ZEKE, Eq. for the adiabatic threshold in the abstract](https://doi.org/10.1063/1.4818982), $70174.5(20)$ cm$^{-1}$, for $I_X$. Using the central value gives 8.70053 eV. Thus the labels translate to 10.50953 and 11.38353 eV on a common binding-energy scale. Extra digits specify the conversion only.
* [ISMS FF03, P8490](https://isms.illinois.edu/2025/schedule/schedule_session.php?sID=1691) reports the discrepancy's magnitude. The reported 20 cm$^{-1}$ agreement concerns a different state. See also the [tagged optical spectrum](https://doi.org/10.1063/1.4935169). I do not infer an absolute composite prediction or its sign from the abstract.
* The public [PEPISCO entry](https://pepisco.psi.ch/data/11) ends its experimental scan at 10.2 eV, below even the assigned $T$ origin. It cannot test the proposed high-energy pattern.

The quantity to explain becomes

$$
G = (I_S-I_X)-(I_T-I_X)=2.683-1.809=0.874\ {\rm eV}.
$$

This difference removes the neutral energy, the ground ion energy and a common additive calibration shift. The comparison is conditional on the $T$ assignment. For positions relative to the lower triplet I use $I_T=I_X+1.809$ and report $x=I-I_T$. This translation sets the reference for one comparison. I also compute the excitation from $X$ without using either excited-state assignment. No disputed energy or 0.4 eV shift enters the electronic surfaces or vibrational overlaps.

## 2. Electronic calculations and a reproducible energy ledger

I computed new Born–Oppenheimer energy samples with [PySCF 2.9.0](https://pypi.org/project/pyscf/2.9.0/), using a single thread. All electronic energies in the verifier include nuclear repulsion and are in hartree. The samples are numerical inputs to the proof. The electronic equations were solved in floating point. The offline verifier starts with these samples.

The coordinates $q=(a,b,c,y,z)$ in Å give the six Cartesian sites in order

$$
(0,0,0),\ (0,0,a),\ (0,0,a+b),\ (0,0,a+b+c),\ (0,y,z),\ (0,-y,z).
$$

The first three are C. The last three are H. These five coordinates span all totally symmetric displacements modulo translation. Define the following centers.

| Center | $a$ | $b$ | $c$ | $y$ | $z$ |
|---|---:|---:|---:|---:|---:|
| i |1.360|1.290|1.070|.940|−.550|
| n |1.380|1.230|1.065|.935|−.550|
| s |1.352|1.276|1.081|.943|−.558|
| t |1.319|1.297|1.081|.940|−.564|
| u |1.435|1.250|1.075|.940|−.550|
| x |1.354|1.228|1.079|.939|−.557|

For each center use, in order, the center, $+h e_i,-h e_i$ successively for each coordinate, then $h(e_i+e_j)$ for $i<j$ in lexicographic order. Here $h=0.008$ Å. The paired and mixed entries denote offsets from the center. The columns of `GRID` are $X_i,S_i,T_i,N_n,S_s,T_t,U_u$, all in 6-31G* with PySCF's default spherical basis functions. Subscripts on this list indicate sampling centers. The first fit to $S,T$ at i gives the centers s,t after rounding their minima to 0.001 Å. I use their separate local fits for the main calculation and retain the common-center result as a sensitivity check. For the final ground-ion comparison I also used the full symmetric stencil at x (`XGRID`) and the seven-mode stencil at x (`XBEND`). These replace the more distant ground-state fit at i.

For the neutral use UHF, charge 0, spin parameter 1, then unrestricted CCSD. The reference $\langle S^2\rangle$ ranges approximately 0.98–1.03, so its spin contamination is a limitation on the neutral shape. For charge +1, use RHF, spin parameter 0, then restricted CCSD and spin-adapted excitation-energy EOM-CCSD. Freeze three core orbitals throughout. On the first grid the leading single excitation for both roots is HOMO to LUMO with coefficient magnitude above 0.95. At the symmetry checks it has $B_2\to B_1$ character, giving $A_2$. In a two-root calculation at s in 6-31G*, the next singlet and triplet have $B_1\to B_1$ character and vertical energies 5.06878 and 2.64953 eV relative to $X$ **at s**. The latter motivates including $U$. I followed the $B_1\to B_1$ triplet in the u stencil by character among two roots. The other triplet was $B_2\to B_1$. Leading coefficients help track the electronic roots. Ionization amplitudes would require a separate calculation.

The `POINTS` rows give $(X,S,T)$ at s,t,x, first in 6-31G*, then in cc-pVDZ. The comparison below is electronic, without zero-point adjustments.

| Basis | $S-T$ at s | at t | at x | $S({\rm s})-T({\rm t})$ | $S({\rm s})-X({\rm x})$ | $T({\rm t})-X({\rm x})$ |
|---|---:|---:|---:|---:|---:|---:|
| 6-31G* |0.41384|0.47648|0.36532|0.44043|2.36285|1.92242|
| cc-pVDZ |0.41068|0.46946|0.36671|0.43567|2.32473|1.88906|

The two-point gap changes by less than 5 meV across these bases, while the individual excitation energies change by 33–39 meV. This is evidence of useful cancellation for that perturbation. It supplies no bound on missing triples or on a common basis error. A quantitative consequence is that even allowing the larger of the two electronic gaps, an extra differential correction of **over 0.433 eV** would be needed to reach $G$ if both experimental origins are retained. Below I estimate the vibrational part of this correction.

### Repeating the electronic stage

The following is an optional recipe for a scientific Python installation. The inputs to the offline verification are already included. Use the [restricted EOM implementation](https://pyscf.org/_modules/pyscf/cc/eom_rccsd.html). This run used NumPy 2.6.0, SciPy 1.18.1 and h5py 3.16.0. I routed contractions with three or more operands in `lib.einsum` to NumPy's optimized einsum for compatibility with its changed contraction-path format. No external basis file or orbital guess is needed.

```python
import numpy as np
from pyscf import gto, scf, cc, lib

two = lib.einsum
def dispatch(sub, *args, **kw):
    if len(args) < 3:
        return two(sub, *args, **kw)
    kw.setdefault("optimize", True)
    return np.einsum(sub, *args, **kw)
lib.einsum = dispatch

def point(xyz, basis="6-31g*", state="S", roots=1, space=16):
    n = state == "N"
    mol = gto.M(atom=list(zip("CCCHHH", xyz)), basis=basis,
                charge=int(not n), spin=int(n), max_memory=1150, verbose=0)
    hf = (scf.UHF(mol) if n else scf.RHF(mol)).run(conv_tol=1e-11)
    calc = cc.CCSD(hf, frozen=3)
    calc.conv_tol = 1e-9
    calc.conv_tol_normt = 1e-7
    calc.incore_complete = True
    calc.kernel()
    assert hf.converged and calc.converged
    if state in ("X", "N"):
        return calc.e_tot
    obj = calc.EOMEESinglet() if state == "S" else calc.EOMEETriplet()
    obj.conv_tol = 1e-7
    obj.max_cycle = 80
    obj.max_space = space
    e, v = obj.kernel(nroots=roots)
    assert np.all(obj.converged)
    return [(calc.e_tot+a, obj.vector_to_amplitudes(w)[0])
            for a, w in zip(np.atleast_1d(e), np.atleast_2d(v))]
```

Use one root for $S,T$ and two for $U$. For the six point checks use space 18 with two roots at s in 6-31G* and one elsewhere. Orbital symmetry can be checked at the undistorted sites by labeling the RHF coefficients with the PySCF $C_{2v}$ projectors. In the out-of-symmetry $U$ samples use the second triplet, monitoring its dominant excitation. Repeating the electronic solves may change final digits. The absolute electronic energies of $N$ and the cation use different references, so I do not use their difference to set the threshold.

## 3. From energies to harmonic surfaces

### Symmetric block

Write each local quadratic as $V(q_0+d)=c+g^t d+d^t A d/2$. For the grid values $c,p_i,m_i,f_{ij}$ in the order above, set

$$
g_i=(p_i-m_i)/(2h),\quad A_{ii}=(p_i+m_i-2c)/h^2,\qquad
A_{ij}=(f_{ij}+c-p_i-p_j)/h^2.
$$

These are the unique coefficients interpolating the stencil. The mixed differences are one-sided. For these symmetric blocks the verifier checks positivity of all leading minors, then uses $\hat q=q_0-A^{-1}g$ and $\hat V=c-g^t A^{-1}g/2$. Local minima are minima of the interpolants only.

| State | $\hat a$ | $\hat b$ | $\hat c$ | $\hat y$ | $\hat z$ | $\hat V$ (hartree) |
|---|---:|---:|---:|---:|---:|---:|
| $X$ |1.35333|1.23727|1.07971|.93935|−.55721|−115.31972778|
| $N$ |1.38687|1.22985|1.06849|.93218|−.55721|−115.62119417|
| $S$ |1.35239|1.27673|1.08138|.94300|−.55839|−115.23274218|
| $T$ |1.32398|1.29625|1.08178|.94107|−.56290|−115.24895106|
| $U$ |1.43206|1.26764|1.08080|.94971|−.52925|−115.22546718|

The $S,T$ displacements shorten the first carbon bond and lengthen the second, especially for $T$. In $U$ both bonds lengthen. This change in relative sign matters for which progression carries intensity.

### Remaining seven modes

For reproducibility, the columns of `BEND` are $S,T,U,N$ in that order. Here the base geometries are s, t, $(1.432,1.268,1.081,.950,-.529)$ and $(1.387,1.230,1.068,.932,-.557)$ respectively. These are separate curvature samples. The first row contains the base energies. For each of the two blocks below append single positive displacements in order and then all distinct positive pairs in lexicographic order, using step $h_b=0.012$ in each coordinate's units.

* Out of plane, give the three consecutive chain bond vectors transverse $x$ components $u_1,u_2,u_3$ in Å. Keep longitudinal components positive, replacing each length $\ell$ by $\sqrt{\ell^2-u_i^2}$ in the $z$ component, and reconstruct sites by cumulative addition.
* In plane, repeat with $y$ in place of $x$. A fourth coordinate $u_4$ multiplies the two methylene C–H vectors by $1+u_4$ and $1-u_4$ respectively. This coordinate is dimensionless.

These are three $B_1$ and four $B_2$ directions in the stated convention. Reflection changes the sign of each whole block separately, excluding a linear term and all inter-block quadratic terms. Hence the diagonal is $2(p_i-c)/h_b^2$ and the same mixed formula applies. Each block is centered at zero in its own variables. We combine the three blocks additively without changing the symmetric minima. This neglects changes of curvature between the stencil centers and the fitted minima.

### Kinetic metric and quantization

For vectors of atomic velocities use the mass inner product after subtracting each center-of-mass velocity. Apply this to the coordinate Jacobian columns. In the symmetric block there is no rotational component. For either other block further subtract the projection on the rotation with transverse velocity $z_i$ and longitudinal velocity minus the corresponding transverse coordinate. The other rotations are orthogonal by symmetry. This gives the matrix $M$. Use the same neutral reference geometry as in the seven-mode stencil throughout this metric construction. Thus the linear kinetic model uses a common frame and neglects changes of the rotational projection with geometry. Positivity of all three metric blocks also checks independence after removing rigid motion. The dimensions add to $3(6)-6=12$.

Define numerical units by $K=(0.5291772109)^2/1822.888486$, $W=219474.631$ cm$^{-1}$/hartree and $L=27.211386$ eV/hartree. Masses in u are 12 or 13.003355 for C, and 1.007825 for H. The kinetic operator in hartree is $-K\nabla^t M^{-1}\nabla/2$. For each block solve

$$
A r_j=\lambda_j M r_j,\quad r_j^t M r_k=\delta_{jk},\quad
w_j=W\sqrt{K\lambda_j},\quad
D_{j:}=\sqrt{w_j/(WK)}\,r_j^t M.
$$

The verifier stores the mode transform $D$ in the local variable `U`. In coordinates $D(q-\hat q)$ the normalized oscillator has unit Gaussian precision. In the original coordinates that precision is $P=D^tD$ and satisfies $PM^{-1}P=A/K$. The zero-point energy in eV is $Z=L\sum_j w_j/(2W)$. The model origin relative to $T$ is $L(\hat V_f-\hat V_T)+Z_f-Z_T$. One block of $T$ fails the positivity test. Section 5 specifies the replacement for that block.

## 4. Overlaps and verification

In one block write $P$ for the initial and $Q$ for the final precision, $D$ for the final transform, $d=\hat q_N-\hat q_f$, $C=P+Q$, $\mu=C^{-1}Pd$. Completing the square in the two ground-state wavefunctions gives

$$
p_0=\frac{2^k\sqrt{\det P\det Q}}{\det C}
\exp[-d^tP(d-\mu)]
$$

for a block of size $k$. Insert the normalized Hermite generating factor $\exp(\sqrt2\,t^tDq-t^tt/2)$ with $q$ measured from the final minimum. Integration against the product Gaussian and division by the origin amplitude gives

$$
F(t)=\exp(b^tt+t^tRt/2),\quad
b=\sqrt2D\mu,\qquad R=2DC^{-1}D^t-I .
$$

Writing $f_n=\partial^n F(0)$, differentiation yields
$f_{n+e_i}=b_i f_n+\sum_j n_j R_{ij} f_{n-e_j}$ with $f_0=1$ and terms with zero prefactor omitted. Each probability is $p_n=p_0 f_n^2/\prod n_j!$. This retains mode rotation and changes of frequency. In the two undisplaced blocks $b=0$, so odd total quanta within either block vanish. Multiply independent probabilities and add excitation energies. All strengths in this work are **within-channel fractions** under cold, harmonic, coordinate-independent ionization. The relative electronic cross sections of the three channels remain free.

The following are external mathematical inputs. I use the spectral theorem for real symmetric matrices, Sylvester's criterion, the Gaussian integral and completeness of the harmonic-oscillator Hermite basis. The last implies that the omitted probability is exactly one minus the retained sum. No statistical or electronic-structure accuracy theorem is assumed.

The verifier uses exact rational interpolation of $\det(A-zM)$, then brackets all positive roots in wavenumber by sign changes on a 2 cm$^{-1}$ grid and bisection. Requiring as many disjoint sign changes as the degree proves simplicity and exhaustiveness. At each root a nonzero cofactor row supplies the eigenvector, normalized in $M$. All subsequent enclosures round out on a $10^{-48}$ lattice using integer arithmetic. The negative exponential is bracketed by consecutive Taylor sums of orders 80 and 81 for arguments between −10 and 0. The unused alternating tail decreases there. Square roots use integer square root on scaled endpoints. Eigenvector signs cannot change squared overlaps.

For the 12-mode calculation the enumeration retains at most eight quanta **per harmonic block**, discards products whose upper bound is at most $10^{-9}$, and charges all omitted probability against each upper bound. The sum runs over individual vibrational states. Electronic spin weights remain free. The printed tail bound includes every such pruning step. Interval widths quantify rounding of postprocessing alone. The supplied decimals, including all input energies, are fixed numbers for this certificate.


## 5. One unstable bend and its contribution to the energy

### Detection and independent check

The three-dimensional out-of-plane force matrix for $T$ is indefinite. Its terminal diagonal is $-0.02197346$ hartree/Å$^2$. Evaluating its generalized characteristic determinant at signed squared wavenumbers gives disjoint sign changes in $(-497,-496),(329,330),(809,810)$ cm$^{-1}$, where negative means imaginary. This exhausts the degree. Taking the modulus of an imaginary frequency would give a fictitious harmonic zero point.

To check that the lowering survives larger steps I scanned $u=t v$, $v=(0.19,-0.08,1)^t$, using the out-of-plane reconstruction of §3. This direction approximates the soft eigenvector scaled to unit terminal displacement. For this paragraph and the oscillator below, $t$ denotes a displacement in Å. The base point is the **refined** $T$ symmetric minimum rounded to $(1.324,1.296,1.082,.941,-.563)$. The triplet EOM tolerance was tightened to $10^{-9}$. The two columns of `SCAN` are 6-31G* and cc-pVDZ triplet energies. Reflection supplies the negative displacements. The tabulated shifts below are from each scan's own center.

| $t$ (Å) | 0 | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 6-31G* (meV) |0|−2.44|−8.45|−14.86|−17.62|−11.40|11.48|
| cc-pVDZ (meV) |0|−0.89|−3.18|−5.51|−4.95|3.37|26.92|

This is a reproducible instability of the sampled model. The depth is quite basis sensitive. No claim about the exact equilibrium symmetry follows.

### Separable replacement

Use $m=v^tMv=0.854027\ldots$ u for the light isotopologue. Restrict $A,M$ to the plane $v^tMu=0$ and quantize it harmonically. Its two frequencies are 329.15 and 809.78 cm$^{-1}$. Drop its coupling to $t$. For each scan fit $a t^2+b t^4$ by unweighted least squares to all seven energy changes in eV, with zero constant. The operator for the remaining coordinate on the whole line is

$$
H=-\frac{\kappa}{2}\frac{d^2}{dt^2}+a t^2+b t^4,\qquad \kappa=KL/m .
$$

| Bend scan | $a$ (eV/Å$^2$) | $b$ (eV/Å$^4$) | Max sampled residual (meV) | Lowest even energy (meV) | Next even energy (meV) |
|---|---:|---:|---:|---:|---:|
| 6-31G* |−0.226525|0.719076|0.537 or less|1.3002|75.6286|
| cc-pVDZ |−0.114398|0.523084|0.724 or less|7.5113|84.1048|

Add the ground energy directly to the transverse zero points at the symmetric reference. Subtracting a well depth again would count it twice. The two $B_1$ ground contributions are 0.07190 and 0.07812 eV. The second calculation substitutes **only the bend potential** from cc-pVDZ. This is a sensitivity test. The other force constants and minima remain those of 6-31G*. Extrapolation of the quartic beyond the scan, constant mass and separability are model choices. The sampled residual is no bound on them.

### Proof of the level and intensity enclosures

Here I also use the standard spectral theorem and min–max principle for a confining one-dimensional Schrödinger operator, simplicity and positivity of its ground state, and the Hermite oscillator spectrum. The real quartic has $b>0$ and tends to infinity at either end. Its ground state is even by uniqueness and reflection. All eigenvalue counts below refer to the even subspace.

Take width $\alpha=18$ Å$^{-2}$ and basis $\phi_n=\sqrt{n!}\,\psi_n$ where $\psi_n$ are normalized oscillator functions with ground factor $\exp(-\alpha t^2/2)$. For even $n$ the exact matrix action follows from

$$
t^2\phi_n=\frac{\phi_{n+2}+(2n+1)\phi_n+n(n-1)\phi_{n-2}}{2\alpha},
$$
$$
H\phi_n=\kappa\alpha(n+1/2)\phi_n+(a-\kappa\alpha^2/2)t^2\phi_n+b t^4\phi_n .
$$

The verifier builds two trial vectors by nine steps of shifted inverse iteration on the first 18 even functions, rounding the rescaled trial coefficients to rationals. This is only a way of finding witnesses. It computes the Rayleigh quotient $e$ and residual norm $\rho$ of each normalized vector with the **full** action through $n=38$ and weights $n!$. By the spectral theorem $[e-\rho,e+\rho]$ meets the spectrum.

For $r=0.30$ Å$^2$, $b(t^2-r)^2\ge0$ bounds the potential below by $(a+2br)t^2-br^2$. Its slope in $t^2$ is positive. Thus level $j+1$ has lower bound

$$
(2j+5/2)\sqrt{2\kappa(a+2br)}-br^2,\qquad j=0,1,
$$

where the ground level has index zero. The first residual interval is below the first such bound. The second residual interval is above the entire first interval and below the second bound. This proves the identifications without assuming convergence of the truncated diagonalization. For the ordinary isotopologue all four residuals are below $2\times10^{-8}$ eV.

For each trial vector let $g$ be the minimum distance from its Rayleigh quotient to the bounds just proved for **other** even levels. The norm outside the target eigenspace is at most $\rho/g$. Choosing the sign of the exact state, the distance to the normalized trial is at most $\sqrt2\rho/g$. Cauchy–Schwarz gives the same absolute error bound for each overlap with the neutral ground state times the selected final transverse projection, whose norm is at most one. To compute the trial overlap use the auxiliary oscillator of width $\alpha$ along $t$, with the two restricted harmonic modes in the other directions. If $c_i$ are coefficients on $\phi_{2i}$, formula §4 gives the numerator for transverse occupation $n$ as

$$
\sqrt{p_0}\sum_i c_i f_{(2i,n)}/\sqrt{\prod n_j!}.
$$

Divide by $\sqrt{\sum_i c_i^2(2i)!}$ before adding the amplitude error interval and squaring. The auxiliary transform uses $t$ and the two transverse coordinates obtained by inverting the matrix of the three direction vectors. This retains the neutral correlations across those coordinates. I include the first two even levels times transverse states up to four quanta with even total occupation. In particular, odd bend levels paired with odd transverse parity are **unresolved**, not assumed absent. The combined omitted probability is bounded by 0.025 for the ordinary triplet $T$, $2\times10^{-6}$ for $S$ and $4\times10^{-6}$ for $U$ across the four ordinary-isotope variants.

## 6. Spectroscopic result

### Two energy references

The table gives eV for the ordinary isotopologue. The common fit changes the symmetric $S,T$ grids only. Both variants retain the same bend samples and refined $X$ fit.

| Symmetric fit | Bend fit | $S-X$ | $T-X$ | $U-X$ | $S-T$ | $I_T+(S-T)$ |
|---|---|---:|---:|---:|---:|---:|
| local | 6-31G* |2.26778|1.79849|2.50250|0.46929|10.97881|
| local | cc-pVDZ |2.26778|1.80471|2.50250|0.46307|10.97260|
| common | 6-31G* |2.27059|1.79982|2.50250|0.47077|10.98030|
| common | cc-pVDZ |2.27059|1.80603|2.50250|0.46456|10.97409|

Thus $I_X+(S-X)$ in the main calculation is 10.96831 eV. Referencing to $T$ instead moves the prediction by only 4–11 meV across the local variants. This is a consistency check using shared theory. The discrepancy from $G$ remains **0.403–0.411 eV** across these variants. Changes to the $T$ bend treatment cannot affect the direct $S-X$ result. In particular the instability found above is not required to explain a large error in $S-X$.

### Where the intensity goes

The following sticks use the local grids and the 6-31G* bend. Offsets are relative to $T$ and the binding column adds 10.50953 eV. Mode numbers here are increasing frequency within the totally symmetric block. $j(k)$ denotes $k$ quanta of mode $j$, other modes including the bend in their ground levels.

| Channel and excitation | Offset (eV) | Binding (eV) | Fraction of channel |
|---|---:|---:|---:|
| $T$ origin |0|10.5095|0.3510|
| $T$ 3(1) |0.2222|10.7317|0.3507|
| $T$ 3(2) |0.4443|10.9538|0.1595|
| **$S$ origin** |**0.4693**|**10.9788**|**0.6118**|
| $T$ 3(3) |0.6665|11.1760|0.0434|
| **$S$ 3(1)** |**0.7028**|**11.2123**|**0.2775**|
| $U$ origin |0.7040|11.2135|0.4298|
| $U$ 1(1) |0.8319|11.3414|0.2824|
| $S$ 4(1) |0.8525|11.3620|0.0067|
| $T$ 3(4) |0.8886|11.3981|0.0078|
| $U$ 2(1) |0.8890|11.3986|0.0248|
| $S$ 3(2) |0.9362|11.4457|0.0529|

This gives a specific assignment hypothesis. Look on the high binding-energy side of $T$ 3(2) for the $S$ origin. Its main companion is almost coincident with $U$ onset. Even the changes in vibrational model tested here are larger than the local predicted 1.25 meV separation of that pair. In the common fit the separation is 8.36 meV. A fit that allows $U$ to vary freely can absorb intensity from the singlet. Around the historical label there are competing weak lines of several symmetries and an adjacent stronger $U$ fundamental. No unique carrier of the measured intensity there follows from these positions.

The singlet origin and main companion account for at least 88.9% in the local calculation (the unrounded sum exceeds 0.889). Their ratio is 2.20–2.26 across the fits, and **all remaining singlet strength combined is less than 0.182 times the origin**. Thus if an isolated high feature were interpreted as a satellite outside this pair, the associated singlet origin would have to carry over 5.49 times that feature's singlet area under the model. No assumption about the total singlet to triplet photoionization ratio enters this statement.


## 7. A quantitative test using unresolved intensity

Peak matching alone is particularly weak when one progression lands on another origin. Here is a test on *integrated areas*. Its coefficients are conservative and require neither spin-statistical factors nor a fitted cross-section ratio.

Take the following windows in eV relative to $I_T$. Use the same energy axis and normalization in all four. Work with contributions from the three channels after background subtraction and correction for response.

| Area | Window | Purpose |
|---|---|---|
| $A$ | [−0.060, 0.060] | $T$ origin |
| $B$ | [0.360, 0.525] | proposed $S$ origin and $T$ overtone |
| $C$ | [0.565, 0.852] | $U$ and the proposed $S$ companion |
| $D$ | [0.855, 0.905] | disputed label |

Assume an arbitrary nonnegative mixture with one scale per electronic channel. Allow each line's area to be distributed arbitrarily within ±18 meV of its model position. This is a joint allowance for line shifts and broadening, chosen for a test with finite resolution. It is not a property inferred for the historical apparatus. Define two alternatives.

* **Low** uses the computed spectrum including its relative origins.
* **High** retains the computed $T,U$ channels and places the $S$ origin at $x=0.874$ eV. For the first inequality only, any cold high channel entirely above $B$ after smearing works.

For all four ordinary-isotope model variants, the following are **necessary** conditions.

$$
\begin{array}{ll}
{\rm High}: & B\le 0.63 A,\\
{\rm Low}: & D\le 0.10 A+0.21 C .
\end{array}
$$

For either local-grid variant, Low even requires $D\le 0.10 A+0.055 C$. Consequently $B-0.63 A>0$ rules out both High and $T+U$ alone in this family. In Low, the excess lower bounds the **integrated channel strength** of $S$ since its fraction in $B$ cannot exceed one. The converse test near the disputed label uses the independent $C$ control of $U$. For the fixed-shape High variant, a positive $D-0.10 A-0.21 C$ similarly lower bounds the high-channel strength. The tests can both fail to discriminate when $S$ is weak.

**Proof.** For each channel and window, include a line's lower weight if its entire allowed support lies in the window and its upper weight if the support meets the window. Add the full missing-mass upper bound to every upper sum, except where even the origin minus the allowance exceeds the window. No uncomputed cold transition can lie below that origin. For example, the local 6-31G* bounds rounded outward are

| Channel | $A$ | $B$ | $C$ | $D$ |
|---|---:|---:|---:|---:|
| $T$ | [0.35102, 0.37775] | [0.17500, 0.20252] | [0.06150, 0.08742] | [0.00001, 0.03290] |
| $U$ | 0 | 0 | [0.73277, 0.73420] | [0.00001, 0.02779] |
| $S$ Low | 0 | [0.61178, 0.61491] | [0.30125, 0.31053] | [0.00099, 0.01630] |
| $S$ High | 0 | 0 | 0 | [0.61178, 0.61463] |

For each allowed column of the mixture, the verifier checks the upper bound for the left side against the lower bound for the right side. Multiply each inequality by the unknown nonnegative scale and add. The reasoning remains valid if the variants are mixed. The common grid moves a singlet overtone close enough to $D$ that the looser coefficient is appropriate. No experimental rejection is claimed.

For finite tails or contamination, let $\epsilon_A,\ldots,\epsilon_D$ bound absolute area errors relative to the model with bounded support. A sufficient condition for rejecting High is $B_{\rm obs}-0.63 A_{\rm obs}>\epsilon_B+0.63\epsilon_A$, with the analogous sum for Low. A Gaussian FWHM alone does not establish compact support. Significant hot bands, autoionization or a fourth electronic channel can invalidate the test unless independently bounded. If both necessary conditions fail, these assumptions need checking.

## 8. A second test using carbon substitution

Repeat the mass calculation with all three carbons replaced by $^{13}$C, including the changed kinetic metric of the quartic and the same potential coefficients. Use differences *within each isotopologue*, so the isotope shift of the neutral threshold cancels. The following use the local symmetric grids.

| Spacing in meV | Light | Heavy | Change |
|---|---:|---:|---:|
| $S$ origin minus $T$ 3(2), 6-31G* bend |24.98|41.74|+16.76|
| $S$ origin minus $T$ 3(2), cc-pVDZ bend |18.77|35.53|+16.76|
| $U$ origin minus $S$ 3(1), either bend |1.25|9.43|+8.18|

The $U$ to $S$ spacing is independent of how $T$ is treated. Its isotope effect is mainly the softening of the $S$ 1883 cm$^{-1}$ mode to 1813 cm$^{-1}$, with a smaller change in the $U-S$ zero-point difference. In the former test the $T$ overtone moves twice as fast as the corresponding fundamental. Searching for *both* changes gives a check on whether the intensity in $B$ and $C$ comes from the same singlet. This is a prediction conditional on the local surfaces. The absolute separations are too sensitive to curvature to use the last digits as target accuracies.

## 9. What remains open

The analysis favors an assignment problem. A new EOM-CCSD calculation, independent of the disputed value, places most singlet intensity around **10.97 and 11.21 eV**. Taking the published high assignment literally instead requires a large state-specific correction while the calculated $T-X$ term lies within 11 meV of its assignment in the tested ordinary variants. The two close overlaps explain how a signal could be missed. They do not prove that it was detected. There is no certified upper bound on how much higher the true singlet energy could be.

The useful advance is the joint prediction of competing progression positions, relative strengths, bounded area tests, isotope differences and a quantified failure of the symmetric harmonic triplet model. Prior work already performed Franck–Condon simulations and raised reassignment. No claim of priority is made for that suggestion. The calculations here use small bases, approximate geometries, no connected triples, and a separable bend treatment. Effects from other anharmonic or vibronic couplings, symmetry breaking, spin contamination, non-Condon matrix elements, rotational populations and resonant threshold dynamics are uncontrolled. Neither the spread across the variants nor a narrow arithmetic enclosure is a physical confidence interval.

A decisive comparison would require mass-selected intensities and uncertainty estimates spanning all four windows, a response and source-temperature characterization and an allowance for other electronic channels. Corrected areas could be compared directly with §7, preferably with the two differential shifts in §8. Independent larger-basis higher-excitation calculations along the soft coordinate and for both $A_2$ roots would test the inferred cancellation. The present result leaves the actual carrier of the high feature and the empirical presence of $S$ in the historical trace unresolved.

