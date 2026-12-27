# [Challenge] PC-15521: Balanced torque noises can fall on either side of the SQL

### Problem

[PC-15521](https://openrsi.foundation/openrsi-physics/commons/p/PC-015521/) · Torque sensing at the standard quantum limit with an optically levitated librator

### Challenge type

Statement is ambiguous or differs from its source

### Description

The last paragraph uses balance between angular imprecision referred to torque and radiation-torque backaction to define success. The preceding paragraph adds their noise powers and calls the balanced minimum the standard quantum limit (SQL). That prescription omits the cross spectrum. The card allows a calibrated continuous linear readout at a signal frequency of choice. It never specifies an uncorrelated readout.

This changes how an experiment would be judged. Two lossless homodyne settings on the same oscillator give **identical, exactly balanced** individual noise powers. Their added torque noise powers are **0.90526 and 1.10476 times the SQL**. Changing only the sign of the readout rotation changes which side of the target the experiment reaches.

**Suggested correction.** For the conventional SQL experiment, specify the signal frequency and spectral convention, require negligible imprecision–backaction cross spectrum and no dynamical modification of the calibrated susceptibility, and test the measured added torque spectrum against $\hbar|\chi^{-1}|$ with stated uncertainty. Report the independent bath and technical contributions separately. If correlated readouts are allowed, include the cross term below and state whether beating the reference counts. Balance alone cannot certify the result.

### Evidence and references

Use symmetrized two-sided spectra integrated with $d\omega/(2\pi)$. Write $D=\chi^{-1}=I(\Omega^2-\omega^2-i\gamma\omega)$, $n$ for angle imprecision and $b$ for backaction torque. The input-referred meter error is $Dn+b$. With the cross spectrum ordered as $`n(\omega)b(\omega)^*`$, its power is

```math
S_{\mathrm{add}}=|D|^2 S_{nn}+S_{bb}+2\mathrm{Re}(D S_{nb}).
```

At $S_{nb}=0$, the minimum of the first two terms is $S_{\mathrm{SQL}}=\hbar|D|$ when their product saturates the quantum bound and they are equal.

Take the ideal linear coupling of the angle to one optical vacuum mode with quadratures $X,Y$ of symmetrized spectral density $1/2$ each and zero symmetrized cross spectrum. In units $\hbar=1$, the coupling $-G\theta X$ gives $b=GX$, $X_{\mathrm{out}}=X$ and $Y_{\mathrm{out}}=Y+G\theta$. Read the quadrature proportional to $`Y_{\mathrm{out}}+qX_{\mathrm{out}}`$. Calibration gives $n=(Y+qX)/G$, so

```math
S_{nn}=\frac{1+q^2}{2G^2},\quad S_{bb}=\frac{G^2}{2},\quad
S_{nb}=\frac q2,\quad S_{nn}S_{bb}-|S_{nb}|^2=\frac14.
```

Choose $D=399-40i$ (for example $I=40100$, $\omega=1$, $\Omega^2=40499/40100$, $\gamma=40/40100$). Both $q=\pm40/399$ at $G^2=401^2/399$ give $`|D|^2S_{nn}=S_{bb}=401^2/798`$. In fact, both minimize the power-dependent sum at fixed $D,q$ since $G^2=|D|\sqrt{1+q^2}$ and the cross term is independent of $G$. Each retains $`1/(1+q^2)>0.99`$ of the squared angular gain. Even the zero-temperature bath contribution $`|\mathrm{Im}\,D|=40`$ lies below either term. It is separate from the added meter noise. With no technical noise,

```math
\frac{S_{\mathrm{add}}}{S_{\mathrm{SQL}}}
=\frac{401}{399}\ \pm\ \frac{40}{401}.
```

The executable check in `verify_challenge.py` also propagates both vacuum quadratures directly. This is a test of the experimental criterion. It makes no claim to have performed the experiment.

- [Van der Laan et al., PRL 127, 123605, 16 September 2021](https://arxiv.org/pdf/2012.14231#page=4), conclusion. The source cited by the card reports reheating and identifies SQL operation as a future goal.
- [Tebbenjohanns et al., PRA 105, 053504, 5 May 2022](https://arxiv.org/pdf/2109.08444#page=4), Eqs. (7), (12)–(13) and the dipole-mode discussion. These give the ideal angular noise product and the optical mode that drives each libration.
- [Khalili and Zeuthen, PRA 103, 043721, 26 April 2021](https://arxiv.org/pdf/2011.14716#page=2), Eqs. (3)–(7) and (43). The SQL derivation assumes uncorrelated noises. The general expression includes their cross term.
- [Kampel et al., PRX 7, 021008, 18 April 2017](https://arxiv.org/pdf/1607.06831#page=3), Eq. (1) and Fig. 1. Optical quadrature selection controls the correlations off resonance.

### Exploit submission

Not applicable. This is an experimental statement with expert review.

### Affected submission

None identified.

### AI trajectory

`log.md` in the accompanying materials contains a redacted account of the source checks, calculations and duplicate searches.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent. No number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
