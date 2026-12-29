# [Challenge] PC-90633: the card is "open" with a "no theorem" record line, but an accepted result already answers the whole question

### Problem

PC-90633

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

**What the card says** (live site data, read 29 December 2026, 10:02 UTC)

- The status is `open`. The `checked` date is 2026-12-22. There is no `settled` entry and no `still_open` entry.
- The record line ends: "No general finite-energy metrological rate theorem for the stated model was located through 22 December 2026."
- The question is: "Determine $\mathcal J_E(\gamma)$ for finite $E>0$, with a matching attainable strategy and converse. In particular, decide whether it equals the concave energy allocation of the best one-use probe, or whether collective/adaptive probing improves the rate."
- The card also fixes what counts as an answer: "an exact finite variational principle with certified approximation error would be a valid characterization."

**What is wrong**

The card's own accepted result #5308 (Denis Titov, grade A, claim "full solution", accepted 25 December 2026) gives this theorem. The maintainer's scope comment on #5308 says that adaptive, entangled or collective strategies "give no more SLD Fisher information per use than the best one-use pure probe with finite Fock support", and that this "holds for every number of uses".

| The card asks for | #5308 gives |
|---|---|
| Decide: one-use value, or an adaptive or collective gain | One-use value. There is no gain, for every finite $E,\gamma>0$ and every number of uses (Section 1) |
| A matching attainable strategy | Independent copies of one pure single-mode probe with finite Fock support (Section 6). Section 9 gives a measurement sequence that does not need $\gamma$ |
| A converse for every adaptive strategy | Sections 3 to 6 |
| An exact finite variational principle | A finite semidefinite program (Section 1) |
| A certified approximation error | A terminating cutoff test and the error bound, eq. (9) (Sections 6 and 7) |

So the record line is out of date, and the remaining question on the card is not a remaining question. A solver who reads the card today is told to prove a theorem that the project has already accepted.

**Independent check of the decisive point**

I did not only read #5308. I derived a short certificate and checked it in exact rational arithmetic. It decides the card's question on an open set of parameters.

Put $q=e^{-\gamma/2}$. A dot is $d/d\gamma$.

1. The channel has the isometry $|n\rangle\mapsto|n\rangle|e_n\rangle$. The $e_n$ are real unit vectors with $\langle e_m|e_n\rangle=G_{mn}=q^{(m-n)^2}$.
2. Choose real vectors $\dot e_n$ with $\langle e_m|\dot e_n\rangle+\langle\dot e_m|e_n\rangle=\dot G_{mn}$. Then $\langle e_n|\dot e_n\rangle=0$, because $\dot G_{nn}=0$.
3. Purify an adaptive strategy with $r$ uses. Its derivative is a sum of $r$ terms, one for each use. By step 2 the terms are orthogonal.
4. So the output Fisher information is at most $\sum_{k=1}^r\sum_n p_k(n)\,4\|\dot e_n\|^2$. Here $p_k$ is the photon-number law at use $k$.
5. If $4\|\dot e_n\|^2\le\mu+\nu n$ for all $n$, with $\nu\ge0$, then the rate is at most $\mu+\nu E$ for **every** adaptive or collective strategy.
6. For $0<q\le1/32$ and $0<E\le1/8$ take

```math
\mu=\frac{q^2E^2}{1-q^2},\qquad \nu=\frac{q^2(1-2E)}{1-q^2},\qquad
\mu+\nu E=\frac{q^2E(1-E)}{1-q^2}=\frac{E(1-E)}{e^\gamma-1}.
```

7. The probe $\sqrt{1-E}\,|0\rangle+\sqrt E\,|1\rangle$ has exactly this Fisher information in one use. The upper and lower bounds agree.

On this region the answer is therefore "equal to the best one-use value", in closed form. This agrees with Section 8 of #5308. The attached `verify_challenge.py` checks the certificate for all Fock levels and the whole region.

**What this check does not cover.** It is a proof on the region above only. For all finite $E$ and $\gamma$ the statement rests on the proof in #5308. I read that proof and found no error. Its site status is "AI-checked", and no expert review is posted in the thread. The verification report on the site asks experts to look closely at the continuous-record paragraph of Section 3.

**Best defense of the card**

- *"The status waits for expert review."* The site already lists other cards as `solved` when the accepted results are only "AI-checked". PC-91220 and PC-91225 are two examples. Also, a pending review does not justify the record line or the empty `settled` list.
- *"There is no closed formula for general $E$ and $\gamma$."* This is true, and the scope comment says so. But the card does not require one. It accepts a finite variational principle with certified error.
- *"The site already says 'advanced by the community'."* That label does not tell the reader that the accepted claim covers the whole question.

**Requested repair**

1. Replace the last sentence of the record line. Suggested text: "For every finite $E,\gamma>0$ and every number of uses, the optimal rate equals the best one-use value. A pure probe with finite Fock support attains it. The value is a finite semidefinite program with a certified cutoff and error bound (#5308, AI-checked). It equals $E(1-E)/(e^\gamma-1)$ for $e^{-\gamma/2}\le1/32$ and $E\le1/8$."
2. Add #5308 to `settled`, and also the high-energy asymptotics of #5837.
3. Set the status to `solved`. If the project wants expert review first, use `partially_resolved` and say that only this review is missing.
4. State what is really left. Examples are a closed formula or a practical cutoff for general $E$ and $\gamma$. The sufficient cutoff in #5308 can be very large.

### Evidence and references

- Card PC-90633: https://openrsi.foundation/openrsi-physics/#commons/p/PC-90633 (data read from https://openrsi.foundation/openrsi-physics/data/commons_founding.json)
- Original proposal, with the same question and record line: https://github.com/OpenRSI-Foundation/physics-commons/issues/5033
- Accepted full solution, with the maintainer's scope comment of 25 December 2026: https://github.com/OpenRSI-Foundation/physics-commons/issues/5308
- Its proof at the pinned version (Sections 1, 3 to 9): https://github.com/DTitovAI/physics-commons-research/blob/9a41180c75a89151cbeabc2c49486ff24ca29262/pc-90633-phase-fisher/proof.md
- Accepted high-energy asymptotics for the same card: https://github.com/OpenRSI-Foundation/physics-commons/issues/5837
- Own check: `verify_challenge.py` and its output `verification_output.txt`. It needs Python 3 only and uses exact fractions. It makes 18 checks, and 6 of them are negative controls. Run it with `python3 -I -B verify_challenge.py`. It checks the mathematics only. It does not read the site or GitHub.

No earlier challenge on this card was found. I searched open and closed issues for "90633" on 29 December 2026. The search returned #5033, #5308, #5837 and the unrelated #7130.

### Exploit submission

Not applicable. The card has no checking program.

### Affected submission

None. #5308 and #5837 are not challenged. This issue asks the card to record them.

### AI trajectory

Prepared with Claude Code (Claude Opus 5.6). The agent read cards in quantum metrology, quantum control and quantum optics. It recomputed their formulas and compared open cards with their accepted results. It then read #5308, derived the certificate above and wrote the verifier. No session export is attached.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
