# PC-90916 · Checking the exchange convention in a quantum magnetic sensor

[Read the local Challenge draft](challenge.md) · [Primary sources](sources.md) · [Audit and duplicate searches](log.md) · [Recorded run](verification_output.txt)

The coefficient of $`\mathbf S_A\cdot\mathbf S_B`$ in PC-90916 is $J$. At the reference separation the cited paper uses $-2J_0$. This changes the span of the comparison by a factor of two and reverses the sign for individual settings. The proposed edit preserves the stated optimization domain and the existing solution record.

## Reproduce offline

Run the following command in this directory using Python 3.10 or newer. The verifier uses only the standard library, one process and one thread. It needs no network, numerical packages or data files.

```sh
python3 -I -B -S verify_challenge.py
```

The script exits zero on success. To compare with the stored output, run the following in a shell with `pipefail`.

```sh
set -o pipefail
python3 -I -B -S verify_challenge.py | diff -u verification_output.txt -
```

## What the numerical test holds fixed

The test uses the public one-nucleus example of [#7906](https://github.com/OpenRSI-Foundation/physics-commons/issues/7906) at the stated angle. It uses electronic spin operators $\mathbf S=\boldsymbol\sigma/2$, a single spin- $1/2$ nucleus on A and $\mathbf A=\mathrm{diag}(2\pi\cdot60,0,0)$ in radians per microsecond. The rate triple $`(k_b,k_f,\gamma)`$ is $(0.1,1,1)$ in inverse microseconds. The field lies in the $xz$ plane at $\theta=27.2^\circ$ from $z$. The static exchange coefficient is $J=-d$. Only this coefficient changes in the negative controls.

With $g=2.0013$, $B=50\times10^{-6}$ T and $r=17.2\times10^{-10}$ m, convert SI inputs to angular frequencies per microsecond using

```math
d=10^{-6}\frac{\mu_0(g\mu_B)^2}{2hr^3},\qquad
\omega=10^{-6}\frac{2\pi g\mu_B B}{h}.
```

These follow from the card with $\hbar=h/(2\pi)$. The code keeps the unrounded $d$ in both the dipole tensor and the exchange coefficient.

## How the certificate works

1. **Reduce the spin space.** The only nuclear term is $`A_{xx} S_{Ax} I_x`$. The source is proportional to the nuclear identity, and none of the loss operators mixes the two $I_x$ sectors. The two electronic Hamiltonians, in Pauli product notation, are

```math
H_\pm=\frac{J+d}{4}(XX+YY)+\frac{J-2d}{4}ZZ
-\frac{\omega}{2}\big[\sin\theta(XI+IX)+\cos\theta(ZI+IZ)\big]
\pm\frac{A_{xx}}4 XI.
```

2. **Solve before normalizing.** Set the injection scale to one since it cancels. Write $P_S=(II-XX-YY-ZZ)/4$. For each sector solve $`M_\pm Y_\pm=P_S`$ and $`M_\pm Y'_\pm=-M'_\pm Y_\pm`$ with derivatives per radian, where

```math
M_\pm(Y)=i[H_\pm,Y]+\frac{k_b}{2}\{P_S,Y\}+k_fY-\mathcal R_{\rm URF}(Y).
```

   On a Pauli product with $w$ nonidentity factors, $-\mathcal R_{\rm URF}$ multiplies by $\gamma w$. For each nonidentity factor the two anticommuting Pauli axes contribute $\gamma/2$ each. The commutator is skew for the Hilbert–Schmidt inner product. The loss terms have nonnegative quadratic form and $`k_f>0`$, so the steady state is unique. Set $`R=(Y_++Y_-)/2`$ and use the same average for $R'$. Verify $`k_f\mathrm{Tr}R+k_b\mathrm{Tr}(P_SR)=1`$ and its derivative.

3. **Compute the information of the surviving electronic state.** Let $\sigma=R/\mathrm{Tr}R$ and $\sigma'=(R'-\sigma\mathrm{Tr}R')/\mathrm{Tr}R$. For $p=\mathrm{Tr}(P_S\sigma)$ compute $`F=(p')^2/[p(1-p)]`$. Solve $(L\sigma+\sigma L)/2=\sigma'$ for the symmetric logarithmic derivative. Evaluate $\mathcal F=\mathrm{Tr}(L\sigma')$ and check consistency with $\mathrm{Tr}(\sigma L^2)$. The reported quantities are per copy.

4. **Enclose arithmetic errors.** The spin splitting and endpoints use exact rational numbers. The numerical certificate uses integer interval endpoints on a $10^{-100}$ grid with outward rounding. Successive partial sums bound the alternating series for $\pi=16\arctan(1/5)-4\arctan(1/239)$ and for sine and cosine. Gaussian elimination encloses every arithmetic operation and rejects any pivot interval containing zero. For the symmetric anticommutator map, positive unpivoted pivots certify positive definiteness. The script also checks all reconstructed residuals. Displayed bounds round outward once more.

## Controls and scope

The direct and correctly converted calculations reproduce all four six-decimal reference values in [#8879, Result, item 4](https://github.com/OpenRSI-Foundation/physics-commons/issues/8879). Starting with the numerical label $-d$, copying it, changing only its sign, or halving it without reversing the sign all produce QFI below $0.01$ per square radian. The correct paper label is $+d/2$.

The fine enclosures use the nominal CODATA inputs in [sources.md](sources.md). A second run inside the script allows $d$ and $\omega$ to vary independently by $\pm10^{-6}$ rad/µs, with $J$ tied to the perturbed $d$. This is a deterministic sensitivity check. It assigns no probability to physical constants. The direct and copied cases remain on opposite sides of the floor throughout that box.

This audit checks the published exchange convention and one public calibration case. It makes no independent claim about the four-nucleus saturation proof. All materials are local. Licensing, authorship and public credit consent remain unchecked for the contributor.
