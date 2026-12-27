# [Challenge] PC-6810: A lossless bypass changes the optimal phase precision

### Problem

PC-6810

### Challenge type

Statement is ambiguous or differs from its source

### Description

The [statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6810) allows “controlled spatial transformations between passes” without saying what modes they act on. Must every surviving path cross a specimen pixel on each pass, or can a unitary store amplitude in a lossless path outside the specimen and return it later?

That choice changes the answer even for a phase difference between two identical lossy pixels. With all paths through the specimen, uniform nonadaptive probing is optimal in the example below. Adding one empty path permits **22.51% more Fisher information** at the same two damage budgets. The gain uses fixed settings. It cannot be attributed to adaptation or to estimating a common phase.

Please specify the spatial modes of each pass, or score the two versions separately. For example, define the surviving amplitude map as the diagonal pixel mask alone in one version and its direct sum with the identity on lossless storage modes in the other. Allow inter-pass unitaries on the stated space. Specify whether the error is local and where the expected damage constraints apply.

### Evidence and references

**Common assumptions.** Use independent single electrons, unitary spatial controls within each probe, an exit readout and a loss flag with no inelastic information. A probe's pass count and controls may depend on earlier probes. Charge only expected inelastic events, evaluated at zero phase. Write the phases as $\mu\pm\delta/2$ and use a locally unbiased estimator of $\delta$ there, treating $\mu$ as a nuisance. Each pixel multiplies surviving amplitude by $r$ times its phase factor. Set

```math
\eta_1=\eta_2=\eta=9/10,\quad r=\sqrt{\eta},\quad m=15,\quad
D=1-\eta^m,\quad d_1=d_2=D/2.
```

**Every path crosses the specimen.** For $k$ passes survival is $\eta^k$, independent of phase, and total expected damage is $1-\eta^k$. Conditional on survival, the generator for $\delta$ is a sum of $k$ unitary conjugates of $\mathrm{diag}(1/2,-1/2)$. Its eigenvalue range is at most $k$. The conditional quantum Fisher information is bounded by four times the generator variance, hence by $k^2$. Including loss gives at most $k^2\eta^k$ per initial electron. Conditional scores have mean zero, so their cross terms vanish under adaptation between probes. Summing their expected information and charging each probe's damage gives

```math
F\le D\max_{k\ge1}R_k,\qquad R_k=\frac{k^2\eta^k}{1-\eta^k}.
```

For $k\ge19$, $`\eta(2/k+1/k^2)(1-\eta^k)<351/3610<1-\eta`$, which implies $`R_{k+1}<R_k`$. Exact comparison of $k=1,\ldots,19$ gives the unique maximum at 15. One uniformly split electron making 15 identical passes attains the bound. In the symmetric and antisymmetric pixel basis $s=(|1\rangle+|2\rangle)/\sqrt2$, $a=(|1\rangle-|2\rangle)/\sqrt2$, prepare $s$ and read out $(s\pm i a)/\sqrt2$. The two probabilities are $\eta^m(1\pm\sin(m\delta))/2$. Hence

```math
F_{\mathrm{through}}=225\eta^{15}=46.325504721296\ldots
```

**One extra lossless path.** Use two independent electrons, each initially in the bypass mode $b$. Before pass $j=1,\ldots,m$, rotate the real $(s,b)$ amplitudes, leaving $a$ fixed. Design the rotations once at zero phase so the incoming, unnormalized $s$ amplitude is $u_j=r^{m-j}/\sqrt2$. The remaining squared norm before this rotation is

```math
P_j=1-(1-\eta)\sum_{\ell<j}u_\ell^2.
```

A real rotation to $`(u_j,\sqrt{P_j-u_j^2})`$ always exists since $`P_j\ge1-D/2>1/2\ge u_j^2`$. Each electron causes damage $`(1-\eta)\sum_j u_j^2=D/2`$, split equally across the pixels. The pair spends exactly $d_j$ at each pixel.

At the exit $s$ has amplitude $r/\sqrt2$. The derivative of the $a$ amplitude with respect to $\delta$ is

```math
\frac{i}{2}\sum_{j=1}^m r^{m-j+1}u_j
=\frac{irQ}{2\sqrt2},\qquad Q=\frac{1-\eta^m}{1-\eta}.
```

Each pass injects $iru_j/2$ into this derivative, and each remaining pass attenuates it by $r$. The same two readout ports now have probabilities $\eta/4$ each and slopes $\pm\eta Q/4$. The bypass and loss probabilities have zero slope. A common phase changes only imaginary components of the real symmetric and bypass amplitudes to first order, so all probability slopes in $\mu$ vanish. The pair gives

```math
F_{\mathrm{example}}=\eta Q^2=56.7548004677326\ldots>F_{\mathrm{through}}.
```

The local Cramér–Rao bound is attainable here. Assign each electron its port score ($\pm m$ for the uniform probe, $\pm Q$ for the bypass probe, zero for other outcomes) and divide the summed score by the corresponding total information. At the working point this estimator has mean zero, unit contrast derivative, zero common-phase derivative and variance $1/F$. The restricted minimum local mean-square error is about 0.0215864. The bypass example reaches 0.0176197.

**Reproduction and provenance.** Run `python3 -I -B verify_challenge.py`. The script uses rational comparisons and separately propagates the fixed rotations at displaced phases. The example establishes a strict gap without requiring the general multipixel optimum.

- Koppell et al., [Transmission Electron Microscopy at the Quantum Limit](https://arxiv.org/pdf/2201.09183), published [9 May 2022](https://cris.tau.ac.il/en/publications/transmission-electron-microscopy-at-the-quantum-limit/). Figure 1 and Section IV distinguish experimental layouts and discuss spatial modulation between passes.
- Koppell and Kasevich, [Optimal Dose-Limited Phase Estimation without Entanglement](https://arxiv.org/pdf/2203.10137), [v1 18 March 2022, v2 22 November 2024](https://arxiv.org/abs/2203.10137). Figure 1 and Section III explicitly include a reference channel. The calculation above charges inelastic events and uses a two-pixel contrast.
- Qingyun Qian's [solution #6984](https://github.com/OpenRSI-Foundation/physics-commons/issues/6984) of 24 December 2026 already distinguishes both conventions in its [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/69d0def3f40cfad8504e9e9ee1e415abccb56a3c/problems/PC-006810-result/proof.md). The [public card data](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) still leave the mode space unspecified in `PC-006810.statement`. The finite comparison here isolates the effect on the requested benchmark.

### Exploit submission

Not applicable. This is a statement challenge.

### Affected submission

[Issue #6984](https://github.com/OpenRSI-Foundation/physics-commons/issues/6984) explicitly treats both models. Its result is cited for context. No error in that submission is alleged.

### AI trajectory

`log.md` contains a redacted summary of the source checks, calculations and verification. A raw session export is outside these materials.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
