# Literature and verification notes

Checked on 28 December 2026 in Taipei. The candidate is a precise special case of a published numerical conjecture. The choice of 90% transmission comes from the paper's Fig. 3(d). Using a limsup asks whether arbitrarily good probes exist along any unbounded sequence of cutoffs. It does not assume convergence or require a rate.

## Published sources

**[1]** Matheus Eiji Ohno Bezerra, Francesco Albarelli and Rafał Demkowicz-Dobrzanski, [Simultaneous optical phase and loss estimation revisited: measurement and probe incompatibility](https://doi.org/10.1088/1751-8121/ade516), *Journal of Physics A: Mathematical and Theoretical* **58**(26), 265303 (26 June 2025). Peer-reviewed journal article, IOP Publishing. The [Crossref record](https://api.crossref.org/works/10.1088/1751-8121/ade516) gives the DOI, authors, title, venue, issue, article number, date and [publisher landing page](https://iopscience.iop.org/article/10.1088/1751-8121/ade516). The [author record](https://arxiv.org/abs/2504.02893v2) independently links the same journal reference and published DOI.

The locations and short quotations below are from the [opened 39-page author PDF, v2](https://arxiv.org/pdf/2504.02893v2), revised 2 July 2025. Publisher pagination may differ. The journal download returned HTML, so the manuscript supplies the page references.

| PDF location | Evidence and scope |
| --- | --- |
| p. 3, Fig. 1 and introduction | Scheme (1) keeps only the signal. The phrase “probe incompatibility appears to vanish” is qualified as “a numerical confirmation of a previous conjecture”. |
| pp. 6–7, Eq. (13) and Section 2.3 | The probe objective averages individually normalized diagonal QFIs. Different measurements may optimize the two entries. |
| p. 10, Eqs. (23)–(24) | The large- $N$ phase benchmark for loss on one mode is $4\eta N/(1-\eta)$. The loss benchmark is $`N/[\eta(1-\eta)]`$, attainable by a number state. |
| pp. 13–14, Eqs. (31)–(40) | The channel bounds use photon-number mean and variance. Eq. (38) imposes two necessary limits. Before Eq. (39) the authors caution that the example need not be optimal. |
| p. 15, Eqs. (41), (43)–(45) | The input has a hard number cutoff. Eq. (44) gives the binomial amplitudes. Eq. (45) traces over the environment. |
| pp. 16–18, Fig. 3(d), Fig. 4 and Section 4.2 | Iterative see-saw optimization includes $\eta=0.9$. The stated reach of the calculation is $N=1000$ across the examples. Fig. 4 illustrates the photon-number pattern at $\eta=0.1$, a different parameter point. The upper bound that allows noiseless ancillas cannot certify unassisted achievability. |
| p. 28, Section 6 | The conclusion describes compatibility favorably. The evidence for unrestricted single-mode states in Section 4.2 is finite numerical optimization. No family with proved asymptotic QFIs is given there. |

**[2]** Francesco Albarelli and Rafał Demkowicz-Dobrzański, [Probe Incompatibility in Multiparameter Noisy Quantum Metrology](https://doi.org/10.1103/PhysRevX.12.011039), *Physical Review X* **12**, 011039 (1 March 2022). Verified against [Crossref](https://api.crossref.org/works/10.1103/PhysRevX.12.011039) and the [author record](https://arxiv.org/abs/2104.11264v2). In the [opened author PDF](https://arxiv.org/pdf/2104.11264v2), p. 10, Section IV.C, Eqs. (33)–(34) and the paragraph before Section IV.D, the authors write “the asymptotic bound indicates that there is no incompatibility”. Appendix H.3 gives the calculation. This is a bound for a channel model with single-photon paths. Equality of the channel bounds supplies no sequence of one-mode cutoff states.

## Follow-up and prior-art review

**[3]** Matheus Eiji Ohno Bezerra, [From the Hong-Ou-Mandel Effect to Quantum Sensing: Interference of Nonclassical Light with Partial Distinguishability and Noise](https://arxiv.org/abs/2607.03636), PhD thesis posted 3 July 2026. The author identifies [1] as a source for the thesis. In the [opened PDF](https://arxiv.org/pdf/2607.03636), chapter 5, Section 5.2, Figs. 5.2–5.4, the single-mode calculation still uses numerical optimization. The analytic treatment around Eqs. (5.59)–(5.61) uses two modes. The thesis serves as a follow-up check.

I screened [OpenAlex's citing works](https://api.openalex.org/works?filter=cites:W4411334672&per_page=100&select=id,doi,title,publication_date,ids,locations) for [1]. Its journal DOI and manuscript identifier both resolved to W4411334672. All 10 citing records were returned. [INSPIRE's citation query](https://inspirehep.net/api/literature?q=refersto:recid:2908035&size=100&fields=titles,arxiv_eprints,dois) gave six records, all within those ten. I checked titles and abstracts and read the relevant sections for close matches.

| Citing work | Distinction from the proposed limit |
| --- | --- |
| J. Jayakumar, M. Barbieri and M. Stobińska, [Measurement compatibility in multiparameter quantum interferometry](https://doi.org/10.1103/m8l6-8nct), *Phys. Rev. A* **112**, 042604 (2025), [PDF](https://arxiv.org/pdf/2504.18324), Figs. 2–6 | Tests measurement compatibility for specified interferometric probes, including a reference arm. |
| J. Jayakumar, [Joint precision limits and measurement compatibility in realistic quantum photonics sensing](https://repozytorium.uw.edu.pl/handle/item/179210), 2026, chapter 4 | Compares interferometric measurements with known reference-arm loss and also discusses equal losses in both arms. |
| J.-D. Zhang et al., [Loss-tolerant simultaneous two-parameter estimation in a two-channel optical network](https://arxiv.org/abs/2611.35633), 2026, [PDF](https://arxiv.org/pdf/2611.35633), p. 1 | Uses two channels, a cat state and a coherent input. |
| [Dose-efficient Quantum Phase Estimation in Lossy Optical Interferometry](https://doi.org/10.1364/OPTICA.595738), 2026, [PDF](https://arxiv.org/pdf/2606.14254) | Optimizes phase information per dose. Loss is not a second objective. |
| [Multiparameter quantum-enhanced adaptive metrology with squeezed light](https://doi.org/10.1038/s41467-026-73069-1), 2026 | Joint parameters are phase and squeezing. |
| [Robustness and optimization of N00N-state interferometry](https://arxiv.org/abs/2603.13144), 2026 | Restricted interferometric family with asymmetric losses. |
| K. Jordan, [Quantum Optical Metrology Using Two-Photon Interference](https://doi.org/10.20381/ruor-31696), 2026 | Pairs of photons for delay estimation and spectroscopy. |
| [Restoring Heisenberg Scaling in Hamiltonian Estimation despite Noise Uncertainty](https://arxiv.org/abs/2611.15487), 2026 | Hamiltonian estimation with uncertain noise and control. |
| [Multiparameter quantum estimation in a photon system induced by gravitational redshift](https://arxiv.org/abs/2608.00550), 2026 | Initial phase and weight in a noisy redshift model. |
| [Multiparameter quantum estimation with a uniformly accelerated Unruh-DeWitt detector](https://arxiv.org/abs/2601.02689), 2026 | Accelerated detector and scalar field model. |

I also searched the 2024–2026 literature by topic and author. Examples of the actual web queries follow.

- `after:2023-12-31 before:2025-01-01 phase loss simultaneous parameter estimation single-mode single optical mode "phase and loss" probe incompatibility photon loss interferometry`
- `"probe incompatibility" "phase and loss" 2026 single mode non-Gaussian analytical proof vanishing`
- `2026 quantum optical phase loss estimation no ancilla performance "probe incompatibility" arxiv 2026 Bezerra photon number tooth states transmissivity`
- `"phase and loss" "single-mode" quantum sensing "2026" probe incompatibility proof attainability Fock states phase-loss transmission bound 2026 after:2025-09-01`

For comparison, the 2024 [photonic sensor-network bounds](https://doi.org/10.1103/PhysRevResearch.6.013246) treat functions of local phase shifts or displacements. The 2026 [Gaussian-state bound calculation](https://doi.org/10.1038/s42005-026-02550-6) treats a restricted probe family. Neither resolves the single-mode supremum. A supplementary OpenAlex search for all recent citations to [2] was rate-limited. The counts above refer to [1].

**Assessment.** I found no proof or refutation for the stated fixed-transmissivity limsup. A finite optimization, saturation with a retained mode, or an impossibility result for a common measurement would each leave this question unsettled. Citation indexes and keyword searches cannot exclude very recent or unindexed work.

## Why the benchmark is checkable

These derivations support the accompanying script. The five-component bound is an independent finite example prepared for this proposal.

### Upper bounds and normalization

Write $n$ for the input number with law $|c_n|^2$, $\mu=E[n]$, $V=\mathrm{Var}(n)$ and $\ell|n\sim\mathrm{Binomial}(n,1-\eta)$. For the phase, multiply each vector $v_\ell$ by $e^{-ia\ell\phi}$ in a purification with orthogonal loss labels. The reduced state is unchanged. Its QFI is at most the pure-state QFI of this purification, namely

```math
4\mathrm{Var}(n-a\ell)=4[(1-a(1-\eta))^2 V + a^2\eta(1-\eta)\mu].
```

Minimizing over $a$ gives $`4\eta\mu V/[(1-\eta)V+\eta\mu]`$. For transmissivity, differentiating the real binomial amplitudes in the original purification gives the upper bound $`\mu/[\eta(1-\eta)]`$. These calculations justify the pointwise inequalities used in the draft, including at finite cutoff. A purification supplies an upper bound even when its extra register is physically inaccessible.

### Small systems

For real input amplitudes $`c_j=a_j/\sqrt{j! Z}`$ with $`Z=\sum_j a_j^2/j!`$, write $\rho=DRD$ at zero phase. Here $D_{jj}^2=\eta^j/j!$ and

```math
R_{ij}=Z^{-1}\sum_{\ell=0}^{N-\max(i,j)}
a_{i+\ell}a_{j+\ell}(1-\eta)^\ell/\ell! .
```

With $\partial_x\rho=DBD$, the substitution $L_x=DXD$ gives $RD^2 X+XD^2 R=2B$. Remove the common factor $i$ on both sides for phase. The remaining arithmetic is rational. The code checks trace, symmetry, the full residual, Fock states and exact two-level formulas. The highest occupied level fixes the matrix size, so the triangular loss vectors span the output space.

For $(|0\rangle+|1\rangle)/\sqrt2$ the actual $F_{\eta\eta}=55/18$. Counting both surviving and lost photons would yield $50/9$. The negative control intentionally equates them and must fail.

### A finite lower bound using only the output

Take $N=4096$, $d=256$, $K=5$, and $n_j=3072+jd$ for $`0\le j<K`$. Put $`W=n_{K-1}-n_0=1024`$ and $`c_{n_j}=1/\sqrt K`$. Define $`p_{j\ell}=\Pr(\ell\mid n_j)`$, $`q_\ell=\sum_j p_{j\ell}/K`$ and $`I=\{230,\ldots,485\}`$. The normalized branch $`u_\ell=v_\ell/\sqrt{q_\ell}`$ has number variance $`V_\ell=\mathrm{Var}(n_j\mid\ell)`$.

**Phase.** For $\ell\in I$ all output numbers are congruent to $-\ell$ modulo $d$. Exactly one member of $I$ corresponds to each residue. On that residue subspace use
$`A=2\partial_\phi(|u_\ell\rangle\langle u_\ell|)`$
at phase zero. The direct sum is a single output observable. This design does not reveal the true loss. Losses outside $I$ can occupy the very same subspaces.

For each branch in $I$, the variational expression $2\mathrm{Tr}(A\partial_\phi\rho)-\mathrm{Tr}(\rho A^2)$ contributes $`4q_\ell V_\ell`$. Indeed, $A$ on its subspace is the pure-state symmetric logarithmic derivative and has norm $2\sqrt{V_\ell}\le W$. For every branch, the derivative of its normalized projector has trace norm $2\sqrt{V_\ell}\le W$, since its two nonzero singular values, when present, are $\sqrt{V_\ell}$. Thus every out-of-band branch contributes at least $-3q_\ell W^2$. Linearity in the state and derivative gives

```math
F_{\phi\phi}\ge4\sum_{\ell\in I}q_\ell V_\ell-3W^2\Pr(\ell\notin I).
```

**Transmissivity.** Count surviving photons $r$. The joint law of the hypothetical input label $n$ and the count $r$ is a uniform mixture of binomials. This classical mixture gives exactly the observed count distribution after summing over $n$. The joint log-likelihood derivative is $`(r-\eta n)/[\eta(1-\eta)]`$. The log-likelihood derivative of the observed counts is its conditional mean given $r$. By the law of total variance the count Fisher information is

```math
\frac{\mu}{\eta(1-\eta)}-\frac{E[\mathrm{Var}(n\mid r)]}{(1-\eta)^2}.
```

Decode $n$ by the nearest $\eta n_j$ to $r$. Its mean squared error bounds the conditional-variance term from above and is at most $W^2 e$, where $e=\Pr(|r-\eta n|\ge\eta d/2)$. Count information is a lower bound on the QFI, hence $9F_{\eta\eta}/(100N)\ge \mu/N-9W^2e/N$.

**Integer certificate.** Each probability $p_{j\ell}$ has numerator $`\binom{n_j}{\ell}9^{n_j-\ell}10^{N-n_j}`$ over $10^N$. The script checks each normalization. For each loss in $I$ it rounds the weighted variance numerator down by less than one unit before division by $K10^N$. Reported decimals are also rounded down. A second calculation using direct binomial coefficients and pairwise squared number differences reproduced the nine decimal places in `verification_output.txt`. The two observables certify separate QFI entries for the same input.

## Preparation record

Codex read the supplied brief and the live issue form, screened published candidates, traced [1] to its DOI and author PDF, reviewed citing work and compared the question with both live catalogs and open and closed GitHub issues. It drafted the fixed-point question and derived and tested the finite certificate with Python's standard library. This summary omits private prompts, credentials and local paths. No issue or material was published.
