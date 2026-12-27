# [New problem] Can one optical mode approach both phase and loss sensitivity limits at 90% transmission?

### Field

Quantum Estimation and Quantum Metrology • Multiparameter optical sensing

### Statement

A sample shifts the phase of light by $\phi$ and transmits a fraction $\eta$ of its intensity. Can the same input state come arbitrarily close to both single-parameter quantum Fisher information (QFI) limits as the photon cutoff grows? Evaluate both derivatives locally at $(\phi,\eta)=(0,9/10)$, holding the input fixed. The two parameters may be measured separately.

For each positive integer $N$, allow one use of the sample and a single pure input mode
$`|\psi\rangle=\sum_{n=0}^N c_n|n\rangle`$ with complex coefficients satisfying $`\sum_n |c_n|^2=1`$. Coherences between different photon numbers are allowed. There is no retained ancillary system or reference mode. Loss couples the signal to vacuum. Only the following output is available, with no record of the number $\ell$ lost [1, Eqs. (41), (44)–(45)].

```math
\rho=\sum_{\ell=0}^N |v_\ell\rangle\langle v_\ell|,\qquad
|v_\ell\rangle=\sum_{n=\ell}^N c_n e^{in\phi}
\sqrt{\binom n\ell \eta^{n-\ell}(1-\eta)^\ell}\,|n-\ell\rangle .
```

For $`x\in\{\phi,\eta\}`$ define the Hermitian symmetric logarithmic derivative by $`2\partial_x\rho=L_x\rho+\rho L_x`$, taking the kernel-to-kernel block to be zero. Set $`F_{xx}=\mathrm{Tr}(\rho L_x^2)`$. Define

```math
S_N=\sup_{\psi}\frac12\left(\frac{F_{\phi\phi}}{36N}+
                         \frac{9F_{\eta\eta}}{100N}\right).
```

**Prove or disprove $`\displaystyle\limsup_{N\to\infty} S_N=1`$.** Each ratio is at most one. Equivalently, is there a sequence of cutoffs tending to infinity and probes for which both ratios tend to one? The denominators are the linear single-parameter bounds $4\eta N/(1-\eta)$ and $`N/[\eta(1-\eta)]`$ evaluated at the stated point. The question concerns compatibility of the probe. It imposes no joint measurement requirement.

### Best known result

Ohno Bezerra, Albarelli and Demkowicz-Dobrzanski (2025) give bounds and numerical evidence for asymptotic compatibility [1, Sections 4.1–4.2, Fig. 3(d)]. For input photon-number mean $\mu$ and variance $V$, their bounds imply here

```math
\frac{F_{\phi\phi}}{36N}\le \frac{\mu}{N}\frac{V}{V+9\mu},
\qquad
\frac{9F_{\eta\eta}}{100N}\le\frac{\mu}{N}
```

with both sides taken as zero for vacuum. Thus $\mu/N\to1$ and $V/\mu\to\infty$ are necessary. The paper gives states meeting these moment conditions and numerically optimizes the two QFIs. The 2026 thesis [3, Section 5.2] revisits the numerical results. Neither the moment conditions nor the earlier channel bound [2, Section IV.C] establishes simultaneous achievability with only the surviving mode.

This question isolates the fixed $\eta=0.9$ case of the numerical conjecture in [1, p. 3 of the author PDF]. It uses the linear limits in Eqs. (23)–(24) even at finite $N$, so the plotted finite-cutoff scores need not equal $S_N$.

### Why it matters

A number state is optimal for sensing loss and carries no phase information. Large photon-number fluctuations favor phase sensing [1]. Resolving the limit would tell us whether a single optical mode can reconcile these requirements or pays an irreducible sensitivity penalty even before choosing a measurement.

### How an answer can be checked

For a positive answer, give a sequence and rigorous lower bounds for both QFIs with vanishing relative errors. One option is to supply Hermitian observables $A_x$ on the output and bound $`2\mathrm{Tr}(A_x\partial_x\rho)-\mathrm{Tr}(\rho A_x^2)`$ from below. This quantity is at most $F_{xx}$ by completing the square in $`A_x-L_x`$.

For a negative answer, prove $S_N\le1-\epsilon$ for some $`\epsilon>0`$ and every sufficiently large $N$, uniformly over all allowed coefficients. Expert review must check the asymptotic estimates and that no step gives the receiver access to $\ell$.

As a finite benchmark, the accompanying integer calculation certifies $S_{4096}\ge0.752723665$ using equal positive amplitudes on photon numbers $3072,3328,3584,3840,4096$. Its proof is in `sources.md`. This is a lower bound for one cutoff. Neither this calculation nor a finite optimization settles the limit.

### Sources

1. M. E. Ohno Bezerra, F. Albarelli and R. Demkowicz-Dobrzanski, [Simultaneous optical phase and loss estimation revisited: measurement and probe incompatibility](https://doi.org/10.1088/1751-8121/ade516), *J. Phys. A: Math. Theor.* **58**, 265303 (2025). [Author PDF](https://arxiv.org/pdf/2504.02893v2), pp. 3, 10, 13–18.
2. F. Albarelli and R. Demkowicz-Dobrzański, [Probe Incompatibility in Multiparameter Noisy Quantum Metrology](https://doi.org/10.1103/PhysRevX.12.011039), *Phys. Rev. X* **12**, 011039 (2022). [Author PDF](https://arxiv.org/pdf/2104.11264v2), p. 10 and Appendix H.3.
3. M. E. Ohno Bezerra, [From the Hong-Ou-Mandel Effect to Quantum Sensing](https://arxiv.org/abs/2607.03636), PhD thesis (posted July 2026), [chapter 5](https://arxiv.org/pdf/2607.03636), Figs. 5.2–5.4.

### Materials

Local package with `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. Run `python3 verify_proposal.py` with the Python standard library. No public upload.

### Tools used

OpenAI Codex, web and GitHub searches, Crossref, OpenAlex, INSPIRE, PDF text extraction and single-threaded Python integer and rational arithmetic.

### AI trajectory

See “Preparation record” in `sources.md` for a redacted summary of the research, drafting and checks.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
