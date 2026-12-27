# [Challenge] PC-2920: Identical photon counts can pass the stated quantum advantage test

### Problem

PC-2920

### Challenge type

Statement is ambiguous or differs from its source

### Description

The [card](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/b61eb46175a74d6691a3bbbe9541214b521110f5/data/commons/p/146.json) asks for lower mean squared delay error than “a coherent-state receiver” at matched resources. Its title asks for an advantage over the standard quantum limit. These tests give different answers even with **identical data, unit response slopes and a common uncertainty interval**. A coherent receiver can reproduce every estimate in the example below. Choosing which frequency bins to weight more heavily decides who wins.

Please require a common, prespecified risk and a comparison with the **infimum over allowed coherent probes, receivers and estimators** at the same resources and prior information. A lower bound on that infimum above the candidate risk suffices. For a local comparison, specify the operating delay and impose local unbiasedness on both sides. For a finite window, use a shared prior or worst-case risk. If a particular receiver is the intended benchmark, specify its processing and limit the claim to that comparison.

### Evidence and references

**Two sources, one count distribution.** Write $x=\omega(\tau-\tau_0)$ for the residual round-trip delay in phase units, with a known nominal delay $\tau_0$ and known reflector phase. Use two modes at $\omega,2\omega$ over the same observation time. In each bin split a coherent state of amplitude $\sqrt{2}$ and vacuum equally into signal and stored reference. Each arm has one mean photon per bin. For the second source, first apply the single-mode Kerr phase $f(n)=(-1)^{n(n-1)/2}$ to bin 1 before splitting. Both sources use the same modes, observation time and photon-number spectra, so the transmitted energy, bandwidth and reference energy match. Use no additional reference.

The second source is entangled across the arms. In the sector with one photon on each side, its coefficient matrix, indexed by the two frequencies on each side, is proportional to

```math
\begin{pmatrix}-1&1\\1&1\end{pmatrix}.
```

Only the upper left entry has two photons in bin 1. The matrix has rank two. Local projections cannot produce that rank from a product input. The full input has indefinite photon number and is non-NOON. This projection tests the input mathematically. All trials enter the ranging estimate.

Take independent pure loss with known signal transmission $\eta\in[1/4,3/4]$ and reference storage efficiency $1/2$. Recombine the two arms in each bin at a balanced splitter with a quadrature phase bias and count both outputs. For the coherent source these counts are independent Poisson variables with means

```math
\lambda_{j,\pm}=\frac{v\pm s\sin(jx)}2,\qquad
v=\eta+\tfrac12,\quad s=2\sqrt{\eta/2},\quad j=1,2.
```

Indeed the output amplitudes are $`(\sqrt\eta\,e^{ijx}\pm i/\sqrt2)/\sqrt2`$.

For the Kerr source, include the two vacuum loss ports in each bin. Each fixed tuple of detected and lost photon numbers fixes the initial total $n$ in bin 1 by number conservation. Its entire amplitude picks up the same factor $f(n)$. Squaring and summing over the lost counts leaves **every** observed probability unchanged, including no detections. This argument has no photon cutoff.

**A strict win that disappears on the same data.** Let $D_j$ be the plus count minus the minus count. Then $\mathbb E D_j=s\sin(jx)$ and $\mathrm{Var}(D_j)=v$. Compare two ordinary estimates of $x$,

```math
A=\frac{D_1+D_2}{3s},\qquad B=\frac{D_1+2D_2}{5s}.
```

Both means vanish at zero and have derivative one there. Pooling counts gives $A$. Weighting by frequency gives $B$. At $\eta=1/2,\ x=0$, their respective mean squared errors are $2/9$ and $1/5$ **for either source**.

Each estimate even attains the local Cramér–Rao bound for its respective readout at zero. For independent Poisson means $\lambda_i$, the information is $`\sum_i(\lambda_i')^2/\lambda_i`$. Summing the two bins separately at each output gives two means $v$ at zero with slopes $\pm3s/2$, hence information $9s^2/(2v)$. Retaining bin labels gives $5s^2/v$. Their reciprocals are the variances of $A$ and $B$. The same detectors can supply either record for either input.

Throughout $|x|\le1/4$, the bound $|\sin t-t|\le |t|^3/6$ gives $|\mathbb E B-x|\le17|x|^3/30\le17/1920$. Since $v/s^2=1/2+1/(4\eta)\ge5/6$, dropping the nonnegative squared bias of $A$ gives

```math
\mathrm{MSE}(A)-\mathrm{MSE}(B)
\ge \frac{v}{45s^2}-\left(\frac{17}{1920}\right)^2
\ge \frac{1}{54}-\left(\frac{17}{1920}\right)^2 > \frac{1}{60}.
```

Report $\hat\tau=\tau_0+\hat x/\omega$. The Kerr source using $B$ beats the coherent source using $A$ by more than $1/(60\omega^2)$ in delay MSE everywhere in the stated window. Swapping the estimators reverses the result. Giving both $B$ produces an exact tie. In fact the coherent receiver can copy any processing of these counts, so no strict advantage against the optimized coherent benchmark is possible for this protocol.

- The card records a check date of 1 December 2026. Its source, Gallego Torromé and Barzanjeh, [arXiv:2310.07198](https://arxiv.org/pdf/2310.07198) (posted 11 October 2023), pp. 14–15, Eq. (15), and p. 17, discusses the shot-noise scaling and loss. That scaling alone cannot select the finite-energy comparator.
- Kirchmair et al., [arXiv:1211.2228](https://arxiv.org/pdf/1211.2228) (posted 9 November 2012), p. 1, give the Kerr Hamiltonian. In the rotating frame $Kt=\pi$ gives the phase above. The example uses ideal state preparation.
- Run `python3 -I -B -S verify_challenge.py`. The script checks the bound exactly and expands the optical paths in low photon sectors as an independent check. This wording challenge leaves the coherent lower bound in [solution #6635](https://github.com/OpenRSI-Foundation/physics-commons/issues/6635) (24 December 2026) intact.

### Exploit submission

Not applicable. The card uses expert review.

### Affected submission

None identified.

### AI trajectory

`log.md` contains a redacted record of the search, source checks, construction and verification. It is a summary of this AI-assisted audit.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
