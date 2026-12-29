# [Challenge] PC-3286: The same two-photon gate passes on the path qubits and fails for every common output pulse

### Problem

PC-3286

### Challenge type

Statement is ambiguous or differs from its source

### Description

[PC-3286](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3286) requires gate fidelity above $1/\sqrt{2}$ while “taking transmission loss and temporal-mode distortion into account.” Which output modes count as a correct two-qubit output?

A path measurement can accept every pulse shape and detect distortion through the loss of path coherence. A gate feeding another optical circuit can instead be required to deliver the correct paths **and** a common pulse shape. Both tests can use exactly the same Haar average over pure two-qubit inputs, squared overlaps, ideal controlled-Z (CZ) target and unconditional trial counts. For the lossless example below the first gives **$11/15>1/\sqrt{2}$**. The second falls below the threshold even if the reviewer optimizes the common output pulse.

**Suggested edit.** Specify the output space in both the statement and the remaining question. For instance, require the Haar mean of the probability of the ideal CZ output on the two path qubits after tracing out the temporal modes. Assign zero to loss and departures from the dual-rail code, with no renormalization. Report the fidelity in the intended output pulse separately. If pulse matching is essential, designate that second score as the benchmark and specify the target pulse and allowed compensation in advance.

### Evidence and references

**One physical output map.** Use the path basis $00,01,10,11$. Take coincident photons in the same pulse $f=(1,1,1)/\sqrt{3}$ on three orthogonal spectral bins within a narrow band. Set $g=(1,-1,1)/\sqrt{3}$, $u=f\otimes f$ and $v=g\otimes g$. Consider the isometry

$$
V|b\rangle=|b\rangle u\quad (b=00,01,10),\qquad
V|11\rangle=-|11\rangle v .
$$

It extends to a number-preserving unitary on this sector by acting as $-D\otimes D$ on the two pulse registers for path $11$ only, with $D=\mathrm{diag}(1,-1,1)$. Both photons always emerge. Since $\langle u|v\rangle=1/9$, the observed coherence between $11$ and each other path is multiplied by $-1/9$. Its phase is exactly $\pi$ and the other coherences are unchanged. This tests how to score a characterized output map. Whether a Cu₂O device can realize such a map remains a separate experimental question.

**Two unconditional measurements.** For input $|\psi\rangle$, project the paths onto $\mathrm{CZ}|\psi\rangle$. The remaining unnormalized pulse vector is $h=(1-x)u+xv$, where $x=|\langle11|\psi\rangle|^2$. A complex Haar input in dimension four gives $x$ density $3(1-x)^2$ on $[0,1]$, hence $\mathbb E x=1/4$ and $\mathbb E x^2=1/10$. Thus

$$
K=\mathbb E |h\rangle\langle h|
=\frac{12|u\rangle\langle u|+3|u\rangle\langle v|+3|v\rangle\langle u|+2|v\rangle\langle v|}{20}.
$$

1. Accept all pulse modes. The average fidelity is $F_{\rm path}=\mathrm{Tr}\,K=11/15$. Its square is $121/225>1/2$. This test penalizes the reduced interference contrast.
2. Require a fixed normalized joint pulse $w$ as well. The average fidelity is $F_w=\langle w|K|w\rangle$, with every mismatch counted as a failure. For the input pulse, $F_u=257/405$. Even an arbitrary joint pulse obeys

$$
F_w^2\le\lambda_{\max}(K)^2\le\mathrm{Tr}(K^2)
=\left(\frac{11}{15}\right)^2-2\frac{12\cdot2-3^2}{20^2}\left(1-\frac1{81}\right)
=\frac{313}{675}<\frac12 .
$$

Here the subtracted term is twice the determinant on the span of $u,v$, including their Gram determinant. The bound includes all product pulses. Neither calculation discards a trial or changes the input distribution.

**Sources and checks.**

- [Physics Commons public card data](https://openrsi.foundation/openrsi-physics/data/commons/p/164.json), key `PC-003286`, fields `statement` and `still_open`, accessed 29 December 2026. The card is open and uses expert review.
- [Ohadi et al., Science Bulletin 71, 5115–5119 (2026)](https://ohadi.group/publication/ohadi-scib-2026/ohadi-scib-2026.pdf#page=4), author PDF p. 4, “Experimental milestones and quantum benchmarks.” The roadmap states the threshold and discusses mode matching and loss without specifying either output test.
- [Nielsen, Physics Letters A 303, 249–252 (2002), Eqs. (2)–(3)](https://arxiv.org/pdf/quant-ph/0205035). As a cross-check, the reduced path channel has CZ entanglement fidelity $\|3u+v\|^2/16=2/3$, giving $(4\cdot 2/3+1)/5=11/15$. The two verdicts above both use **average** fidelity.
- Run `python3 -I -S verify_challenge.py`. It builds the full nine-dimensional pulse matrix from the four outputs using exact fractions. Compare with `verification_output.txt`. Each separate run with `--case ideal`, `--case wrong-phase`, `--case orthogonal` or `--case bad-norm` must exit 1.

### Exploit submission

_No response_

### Affected submission

_No response_

### AI trajectory

Codex (GPT-6) assisted with public-source review, derivation, verification and drafting. A redacted work record follows. No private transcript is attached.

<details>
<summary>Research and verification record, 29 December 2026</summary>

- Checked the full statement against the public card data and read the roadmap's benchmark section and Fig. 2. Looked for a gate-fidelity definition that selects a temporal output space.
- Searched Physics Commons issues for `PC-3286` in titles, bodies and comments. The [open search](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%22PC-3286%22%20in%3Atitle%2Cbody%2Ccomments%20is%3Aopen&per_page=100) returned zero matches. The [closed search](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%22PC-3286%22%20in%3Atitle%2Cbody%2Ccomments%20is%3Aclosed&per_page=100) returned five unrelated results, including issue #3286 on PC-4071. The padded identifier `PC-003286` returned none. Also checked challenge titles and topical matches for gate fidelity, polaritons and Cu₂O. Found no earlier challenge to this card.
- First checked process versus average fidelity. Then held the average fixed, changed only the output projection, and bounded every common pulse using the trace of the squared moment matrix.
- Ran the standalone verifier, reproduced the saved output byte for byte with `python3 -I -S -O verify_challenge.py`, and checked that each negative control exited 1 separately.

</details>

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
