# [Challenge] PC-12691: A blind guess passes the stated quantum-illumination exponent test

### Problem

[PC-12691](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12691)

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card asks whether a microwave experiment can

> surpass the factor-of-two (3 dB) pairwise-receiver ceiling in the measured symmetric error exponent -log(P_error)/M and demonstrate scaling toward the fourfold (6 dB) quantum Chernoff bound

The ceiling is an asymptotic exponent. The measured quantity is a ratio at finite $M$. The card's sources define the exponent as the limit $M\to\infty$. The card omits the limit. Over a wide range of large $M$, receivers with no quantum advantage then pass.

**A blind guess passes.** A receiver that ignores its data has $P_{\mathrm{error}}=1/2$ for every $M$. Its measured value is $\ln 2/M$. With the coherent-state exponent $`E_{\mathrm{cl}}=\kappa N_S/(4N_B)`$,

```math
\frac{\ln 2/M}{E_{\mathrm{cl}}}=\frac{4\ln 2\;N_B}{M\kappa N_S}.
```

This is above 2 for $`M<2\ln 2\cdot N_B/(\kappa N_S)`$ and above 4 for $`M<\ln 2\cdot N_B/(\kappa N_S)`$. The condition $M\gg1$ does not help. In the card's regime $`N_B/(\kappa N_S)`$ is itself very large.

**A classical radar passes too.** Take an ideal coherent-state transmitter with homodyne detection and no entanglement. In the bright-noise limit its measured value stays above the 3 dB ceiling until its error falls to about 3.1%.

Values for the parameters of the microwave experiment the card cites, $\kappa=0.0302$, $N_S=0.0353$, $N_B=10.8$:

| Receiver | $M$ | $P_{\mathrm{error}}$ | Measured value / $E_{\mathrm{cl}}$ | True exponent / $E_{\mathrm{cl}}$ |
|---|---:|---:|---:|---:|
| Blind guess | 7,000 | 0.5 | **4.01** | 0 |
| Coherent state, homodyne | 50,000 | 0.0623 | **2.25** | 0.956 |

So a pass does not show collective readout, entanglement or any quantum advantage.

**Suggested correction.** In `statement` and `still_open`, replace "the measured symmetric error exponent -log(P_error)/M" by the asymptotic exponent

```math
E=\lim_{M\to\infty}-\frac{1}{M}\ln P_{\mathrm{error}}(M)
```

at fixed $N_S$, $\kappa$, $N_B$ and receiver protocol. Require a lower confidence bound on $E$ above $2E_{\mathrm{cl}}$. One sufficient finite-data estimate uses the full record $y$ of independent $M$-pair blocks:

```math
E\ \ge\ \frac1M\max_{0\le s\le1}\Bigl[-\ln\sum_y p(y|H_0)^s\,p(y|H_1)^{1-s}\Bigr].
```

Here $E$ is the exponent reached by repeating the block and combining the records. By the classical Chernoff theorem the bound is achievable, so a pairwise receiver cannot exceed its own ceiling. A blind guess gives 0. The coherent radar above gives $0.956 E_{\mathrm{cl}}$.

The physics question and its status do not change. This is not a claim that the 3 dB or 6 dB values are wrong.

### Evidence and references

1. [Assouly et al., Nature Physics 19, 1418, 29 June 2023](https://doi.org/10.1038/s41567-023-02113-4), read as [arXiv:2211.05684v2](https://arxiv.org/pdf/2211.05684v2#page=1). This is a listed source of the card. Page 1 defines $`\mathcal E=\lim_{M\to\infty}-\frac1M\log P_{\mathrm{error}}(M)`$ and gives $`\kappa N_S/(4N_N)`$ for the best classical radar, $`\kappa N_S/(2N_N)`$ for pairwise measurements and $`\kappa N_S/N_N`$ for the optimum. Its $N_N$ is the card's $N_B$. Page 2, Eq. (1), infers the exponent from the means and standard deviations of the detector signal. It does not use the raw ratio. Page 4 gives the parameters in the table.
2. [Angeletti et al., Phys. Rev. Applied 20, 024030, 11 August 2023](https://doi.org/10.1103/PhysRevApplied.20.024030), read as [arXiv:2303.18206v1, page 3](https://arxiv.org/pdf/2303.18206v1#page=3). Also a listed source. It defines the exponent as $-\lim_{M\to\infty}\ln(P)/M$.
3. [Tan et al., Phys. Rev. Lett. 101, 253601, 18 December 2008](https://doi.org/10.1103/PhysRevLett.101.253601), read as [arXiv:0810.0534v1, page 3](https://arxiv.org/pdf/0810.0534v1#page=3). Below Eq. (6): $`-\ln[\Pr(e)]/M`$ "converges to $\mathcal E$ as $M\to\infty$". The same bound, $\Pr(e)\le\frac12e^{-M\mathcal E}$, shows that the raw ratio of an optimal receiver exceeds its exponent by at least $\ln2/M$ at every finite $M$.
4. [Karsa et al., Rep. Prog. Phys. 87, 094001 (2024)](https://doi.org/10.1088/1361-6633/ad6279), read as [arXiv:2310.06049v3, page 6](https://arxiv.org/pdf/2310.06049v3#page=6). The posing source. Eqs. (15)–(17) and the text after them state the 6 dB and 3 dB factors for exponents.

**Coherent radar.** From page 3 of Tan et al., the return quadrature has mean $0$ or $\sqrt{\kappa N_S}$ and variance $(2N_B+1)/4$. Combining $M$ pulses with a midpoint threshold gives

```math
P_{\mathrm{error}}=\tfrac12\,\mathrm{erfc}\sqrt{\frac{M\kappa N_S}{4N_B+2}} .
```

Its true exponent is $`\kappa N_S/(4N_B+2)<E_{\mathrm{cl}}`$.

`verify_challenge.py` checks the numerical inequalities with rational enclosures. It uses only the Python standard library. It also checks that the blind guess stops passing at $M=7023$ (6 dB) and $M=14045$ (3 dB), and that the coherent radar no longer passes at $M=70000$.

### Exploit submission

Not applicable. The problem has no checking program.

### Affected submission

None. The accepted partial result #4834 proves $P_{\mathrm{error}}\le e^{-ME}$ with one constant $E$ for all block lengths. That bounds the asymptotic exponent and does not use the raw ratio. Disclosure: Huai-Ming Yu is a co-contributor of #4834.

### AI trajectory

AI-assisted audit. The materials include `log.md`, a summary of the checks. A full session export is not included.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
