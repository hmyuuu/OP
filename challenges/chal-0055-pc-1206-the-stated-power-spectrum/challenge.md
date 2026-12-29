# [Challenge] PC-1206: the stated power spectrum omits the factor exp(−πΩ/ã), so it is wrongly even in Ω and hides a direct measure of ã

### Problem

PC-1206

### Challenge type

Statement is ambiguous or differs from its source

### Description

The [problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1206) samples a Klein–Gordon plane wave along an accelerated worldline and Fourier-transforms it in proper time. It then says:

> The power spectrum is the squared modulus of a Macdonald function K_{-i Omega/a~} whose argument depends on M^2(1 + c_{11}) + …

This is false for every Ω ≠ 0. The transform the card describes gives

```math
P(\Omega)=|\tilde\varphi(\Omega)|^2=\frac{2\,|\mathcal A|^2}{\pi\tilde a^2}\;e^{-\pi\Omega/\tilde a}\;K_{i\Omega/\tilde a}(z)^2,
\qquad z=\frac{\sqrt{\mathcal B}}{a},\qquad \tilde a=\frac{a}{\sqrt{d_c}} .
```

Here $\mathcal B$ is the card's own bracket, $M^2(1+c_{11})+p^2(\dots)+2c_{01}\sqrt{p^2+M^2}\,p\cos\theta$, taken positive. The formula uses the source's convention: wave $e^{i(\omega t-\mathbf p\cdot\mathbf r)}$ and kernel $e^{+i\Omega\tau}$. The opposite kernel changes the exponent to $+\pi\Omega/\tilde a$. No convention removes the factor.

**The missing factor is not a normalization.** It depends on frequency. It also depends on the Lorentz-violating coefficients, through $\tilde a=a/\sqrt{d_c}$.

**It matters for the question asked.** The card asks whether trajectory signatures can be separated from a mass or acceleration shift. Its suggested first step is "a Fisher analysis of the given power spectrum".

- $K_{i\nu}(z)$ is real and even in $\nu$. So the card's formula gives $P(-\Omega)=P(\Omega)$ for all parameters.
- The correct spectrum gives $P(-\Omega)/P(\Omega)=e^{2\pi\Omega/\tilde a}$. This is about 535 at $\Omega=\tilde a$.
- That ratio fixes $\tilde a$. It does not depend on $M$, $p$, $\theta$ or the wave amplitude. A change of field mass cannot imitate it.
- Consider how counts split between $-\Omega$ and $\Omega$, at $\Omega=\tilde a/2$. The Fisher information on $\ln\tilde a$ is about 0.392 per count. The card's formula gives exactly zero.

The ratio alone does not separate $d_c$ from a change of $a$. The rest of the discrimination question stays open.

**A sign in the same passage is also wrong.** The card defines $d\tau^2=(\eta_{\mu\nu}+c_{\mu\nu})dx^\mu dx^\nu$. Its $d_c=c_{01}^2+(1-c_{00})(1+c_{11})$ requires signature $(-,+)$. With that signature the definition makes $d\tau^2$ negative on the particle's worldline. Signature $(+,-)$ does not help, because it gives $c_{01}^2+(1+c_{00})(1-c_{11})$ instead.

**Requested correction**

1. Write $d\tau^2=-(\eta_{\mu\nu}+c_{\mu\nu})dx^\mu dx^\nu$ and state the signature $(-,+,+,+)$.
2. Replace the spectrum sentence with: "For the wave exp[i(ωt − p·r)] and kernel exp(+iΩτ), the power spectrum is proportional to ã⁻² exp(−πΩ/ã) K_{iΩ/ã}(z)², with z = a⁻¹ [M²(1 + c₁₁) + p²(sin²θ + c₁₁ + c₀₀ cos²θ) + 2c₀₁ √(p² + M²) p cosθ]^{1/2}."

The worldline, $d_c$, $\tilde a$ and the bracket on the card are correct.

### Evidence and references

**Proof.** Write the phase along the worldline as $\psi=Ae^{\tilde a\tau}+Be^{-\tilde a\tau}+\text{const}$, as in source Eqs. (106)–(107). Direct multiplication gives $-4a^2AB=\mathcal B$. Also $A-B=\omega\sqrt{d_c}/(a\sqrt{1-c_{00}})>0$. So $\mathcal B>0$ forces $A>0>B$. Set $\nu=\Omega/\tilde a$ and $z=2\sqrt{-AB}$. After a real shift of the integration variable, which only adds a phase,

```math
|\tilde\varphi|=\frac{|\mathcal A|}{\sqrt{2\pi}\,\tilde a}\left|\int_{-\infty}^{\infty}e^{iz\sinh u+i\nu u}\,du\right| .
```

Move the line to $u=v+i\pi/2$. The integrand is entire and decays between the two lines. There $iz\sinh u=-z\cosh v$ and $e^{i\nu u}=e^{-\pi\nu/2}e^{i\nu v}$. The integral is therefore $2e^{-\pi\nu/2}K_{i\nu}(z)$. Squaring gives the stated result.

**Where the slip comes from.** The source is Bailey, Nilsson and Star, [arXiv:2609.33029](https://arxiv.org/abs/2609.33029). I opened v1 (29 September 2026) and v2 (19 November 2026). Equation numbers below are from v2.

- Eq. (109) is correct. It carries the prefactor $\left[(B+i\epsilon)/(A+i\epsilon)\right]^{i\Omega/2\tilde a}$.
- Since $B/A<0$, the phase of that ratio is $\pi$. The prefactor has modulus $e^{-\pi\Omega/2\tilde a}$, not 1.
- Eq. (110) takes the squared modulus and drops it. The card repeats Eq. (110). The same step is in v1, Eqs. (108)–(109).
- Eq. (93) has the wrong proper-time sign. Eq. (94), $(\eta_{\mu\nu}+c_{\mu\nu})U^\mu U^\nu=-1$, contradicts it. The paper states signature $(-+++)$.
- Eq. (111) writes $\alpha=\mathcal B/(4\tilde a^2)$. Its own Eq. (107) gives $\alpha=\mathcal B/(4a^2)$. The two agree only at $d_c=1$. The card does not quote this prefactor, but a corrected card should not copy it.

**Independent source.** The paper takes its method from Alsing and Milonni, [arXiv:quant-ph/0401170](https://arxiv.org/abs/quant-ph/0401170) (v2, 27 August 2004). Their Eq. (8), for a massless wave, keeps the factor $e^{-\pi\Omega c/2a}$ in the amplitude. Their Eq. (9) then gives the Planck form $1/(e^{2\pi\Omega c/a}-1)$. An even spectrum cannot give this.

**Certified values** (units $a=1$):

| Case | $x=\Omega/\tilde a$ | $P(\Omega)$ / card formula | $P(-\Omega)/P(\Omega)$ | Card ratio |
| --- | --- | --- | --- | --- |
| $c=0$, $M=1$, $p=0$ | 1/2 | 0.207880 | 23.1407 | 1 |
| $c=0$, $M=1$, $p=0$ | 1 | 0.0432139 | 535.492 | 1 |
| $c=0$, $M=1$, $p=3/4$, $\cos\theta=3/5$ | 1 | 0.0432139 | 535.492 | 1 |
| $c_{00}=0$, $c_{01}=1/10$, $c_{11}=1/5$, same mode | 11/10 | 0.0315636 | 1003.76 | 1 |

**Verifier.** `verify_challenge.py` uses only the Python standard library and no network. Run `python3 -I -B verify_challenge.py`. It takes about 6 seconds and its stdout is in `verification_output.txt`. It passes 27 checks:

- Exact algebra confirms the equation of motion, the proper-time sign, $A$, $B$ and the bracket.
- Interval arithmetic with proved quadrature bounds encloses the Fourier integral. It starts from the trajectory phase and uses no Bessel identity for that integral.
- Negative controls reject the card's formula, three other wrong exponentials, two sign errors and a wrong acceleration rate. The corrected formula is accepted. At $\Omega=0$, where the card's formula is right, the test accepts it.

**Duplicate check** (29 December 2026). I searched open and closed issues for the card number, the source's arXiv number and "Macdonald". No challenge to PC-1206 exists, and no issue found reports this factor.

### Exploit submission

Not applicable. The card has no checking program. The challenge concerns a formula in the statement.

### Affected submission

The only listed solution is [#7007](https://github.com/OpenRSI-Foundation/physics-commons/issues/7007). Its main result uses trajectories, so this error does not affect it. Its spectral cross-check uses the card's formula, but it compares θ with π − θ at the same Ω and ã. The missing factor cancels there. No change to #7007 is requested.

### AI trajectory

Not exported yet. The submitter should add a link to the redacted session trace here before posting.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
