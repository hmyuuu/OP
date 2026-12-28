# [Challenge] PC-7824: A balanced beam splitter breaks the "known" rule for independent sources

### Problem

[PC-7824](https://openrsi.foundation/openrsi-physics/commons/p/PC-007824/) · When does adaptive linear optics attain the phase quantum Fisher information?

### Challenge type

Other

### Description

The card lists this as a known special case:

> For independent sources with nowhere-vanishing amplitudes, a mixer cannot reach the bound if counting alone misses it.

**This is false.** The card then asks for a necessary and sufficient condition that "should reproduce the cases above". A correct condition cannot reproduce a false case, so the task cannot be completed as written.

**Smallest example.** Send the same state into both ports, with no entanglement between them:

```math
|s\rangle=\sqrt{\tfrac25}\left(|0\rangle+|1\rangle+\tfrac{i}{\sqrt2}|2\rangle\right).
```

All photons of a source share one temporal shape that is never zero, for example a decaying exponential.

| Receiver | Fisher information at $\varphi=0$ |
| --- | --- |
| Counting alone | 192/25 = 7.68 |
| Fixed balanced mixer, then counting | 256/25 = 10.24 |
| Quantum limit | 256/25 = 10.24 |

**It is not a special accident.** For any two identical independent sources, a fixed balanced mixer followed by counting reaches the quantum limit. The proof below takes a few lines. So the listed rule fails for every identical pair for which counting alone is not already optimal.

**The loss from following the rule can be unlimited.** Take two identical laser-like (coherent) beams after a Kerr phase shift. Every photon-number amplitude is then nonzero, as the source paper requires. At a suitable Kerr strength, counting alone gives exactly the ordinary coherent-light value $8\bar n$, where $\bar n$ is the mean photon number per source. The mixer gives more than $8\bar n\thinspace(1+0.86\thinspace\bar n)$, which is Heisenberg scaling.

**The card contradicts itself.** It also says that counting is enough "if no two photon-number components of the state differ by moving one photon from one port to the other". After the balanced mixer, two identical sources always meet this condition.

**The page already links the correction.** Accepted result [#6627](https://github.com/OpenRSI-Foundation/physics-commons/issues/6627) (24 December 2026) states that this rule is false. The problem text was not changed.

**Suggested fix**

1. Replace the quoted sentence by: "For two identical independent sources, a fixed balanced mixer followed by counting always reaches the bound, even when counting alone does not."
2. Add a note that Appendix C.2 of arXiv:2504.05111 (Appendix G.2.a in PRX Quantum) claims the opposite, and that the claim is incorrect.
3. Keep "it should reproduce the cases above", which then refers only to true cases.

The rest of the problem stays meaningful.

### Evidence and references

**Sources opened**

- Card: [PC-7824](https://openrsi.foundation/openrsi-physics/commons/p/PC-007824/), read on 29 December 2026. It was last checked on 19 December 2026.
- Card source: E. Abbasgholinejad, D. Malz, A. Asenjo-Garcia, R. Trivedi, [arXiv:2504.05111v2](https://arxiv.org/abs/2504.05111), September 2025.
- The published version, PRX Quantum 7, 033069 (2026), [doi:10.1103/dmhd-pyct](https://doi.org/10.1103/dmhd-pyct). It keeps the claim. The main text says: "if photodetection is a sub-optimal measurement then adding linear-optics to it alone cannot make it optimal." The argument is in Appendix G.2.a.
- Accepted result [#6627](https://github.com/OpenRSI-Foundation/physics-commons/issues/6627) (Q. Qian) and its [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/8e0c76b2681a7ea95fb6484527c81b407670aea2/problems/PC-007824-result/proof.md).

**Proof for identical sources**

Let $S$ exchange the two ports at all times. The input $|\psi\rangle=|s\rangle|s\rangle$ satisfies $S|\psi\rangle=|\psi\rangle$. The generator changes sign: $SHS=-H$. Hence $\langle H\rangle=0$, and the quantum Fisher information is $4\Vert H\psi\Vert^2$.

The balanced mixer sends $(a+b)/\sqrt2$ to one detector and $d=(a-b)/\sqrt2$ to the other. In these ports $S=(-1)^{N_d}$, where $N_d$ is the number of clicks at detector $d$.

- $\psi$ is even under $S$, so at $\varphi=0$ only records with even $N_d$ occur.
- $H\psi$ is odd under $S$, so only records with odd $N_d$ start to appear.

The probability of odd $N_d$ is $\varphi^2\Vert H\psi\Vert^2$ to lowest order. Its Fisher information tends to $4\Vert H\psi\Vert^2$ as $\varphi\to0$. This is the quantum limit. ∎

The proof needs only a finite $\Vert H\psi\Vert$. It holds for any temporal shape and any correlations inside each source. The mixer is fixed, so no feed-forward is needed.

**Where the published argument fails**

For one click the source derives a $2\times2$ Hermitian matrix $\Lambda^{(1)}$ with zero diagonal. It then says that the only solutions are the two port directions, Eq. (G18). For identical sources

```math
\Lambda^{(1)}\propto\begin{pmatrix}0&-i\\ i&0\end{pmatrix}.
```

The orthogonal pair $(1,1)/\sqrt2$ and $(1,-1)/\sqrt2$ is also a solution. So is every real rotation of the port directions. The later steps keep only the port directions, so they never test the balanced mixer.

**Kerr example**

Each source has amplitudes

```math
c_m=e^{-\bar n/2}\,\frac{\bar n^{m/2}}{\sqrt{m!}}\,e^{i\chi m(m-1)/2},\qquad m=0,1,2,\ldots
```

With $E=e^{-4\bar n\sin^2\chi}$, Poisson sums give

```math
F_{\mathrm{quantum}}=F_{\mathrm{mixer}}=8\bar n\left[1+\bar n(1-E)\right],
```

```math
F_{\mathrm{counting}}=8\bar n-4\bar n(1-E)+8\bar n^2\sin^2\!\chi\,(1-E).
```

At $\bar n\sin^2\chi=1/2$ the last two terms cancel, and $1-E=1-e^{-2}=0.8647$. For 25.5 photons in total, counting gives 102 and the mixer gives 1227. This is an ideal lossless calculation.

**The strongest defences of the card**

- *The card repeats its source correctly.* Yes. The error is in the paper. But the card presents the claim as known and makes it a requirement for the answer.
- *The result needs a rule for outcomes that have zero probability at $\varphi=0$.* We use the limit $\varphi\to0$, as the source does. The card's own first special case needs the same rule: for one photon in each port, counting gives 16 in the limit and 0 without it. In the smallest example at $\varphi=0.002$, where the rule is not used, the mixer gives 10.23998 and counting gives 7.68008.
- *The card speaks of a finite number of photons.* The smallest example has at most two photons per source, and all nine amplitudes are nonzero. The Kerr example covers the source's stronger assumption of nonzero amplitudes at every order.

**Computation.** `verify_challenge.py` uses only the Python standard library. It uses exact rational arithmetic, with rational bounds for the exponential. Run `python3 -I -B verify_challenge.py`; it takes about one second. The output is in `verification_output.txt`: 24/24 checks, `RESULT: CHALLENGE CONFIRMED`. It checks the smallest example at zero and nonzero phase, the failing step, 18 random identical pairs with up to three time bins, and the Kerr formulas against their photon-number series at five parameter pairs. It also reproduces the values 11.839 and 15.806 that the page shows for #6627; they belong to the $\chi=\pi/2$, $\bar n=1$ state cut at five photons.

**Negative controls.** Six false claims are rejected:

- counting also misses the limit when all amplitudes are real;
- a balanced mixer with an extra relative phase of 90° works for the example;
- the balanced mixer works for every independent pair;
- it still works when one source is replaced by its complex conjugate;
- every measurement direction solves the one-click condition;
- counting gives $8\bar n$ at other Kerr strengths.

**What is new here.** The first counterexample is due to #6627, which used identical sources, a balanced mixer and the parity argument, and also located the gap in the proof. New here are the report that the problem text still requires the false case, the statement for all identical pairs, the exact Kerr formulas with an unlimited gap, the contradiction with the card's own first case, and the check that the published version keeps the claim. We searched open and closed issues in this repository for the card number and the paper identifiers. We found no challenge to this card.

### Exploit submission

_No response_

### Affected submission

None. Accepted result #6627 is used as evidence and is not disputed.

### AI trajectory

To be added by the submitter: link to the redacted session trace. Claude Code (`claude-opus-5-6`) was used for the card audit, source checks, proof, exact verifier and write-up.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
