# [Challenge] PC-90370: The card is still marked open, but accepted grade-A result #3582 answers its whole question "no"

### Problem

PC-90370

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The card asks one yes/no question about an exact blockaded CZ gate with separate laser fields $u_1,u_2$ on the two atoms:

> **Can one achieve $C<B=2.931287735220$ with exact closure?**

**The answer is no.** Accepted result [#3582](https://github.com/OpenRSI-Foundation/physics-commons/issues/3582) (claim "full solution", accepted 19 December 2026, grade A) proves $C>2.931542$ for every allowed pulse. This is above $B$ by $0.00025426478$.

**The card does not say so.** I read the public data file on 29 December 2026, ten days after the acceptance.

| Card field | Current text | Problem |
| --- | --- | --- |
| `status` | `open` | The question as posed is settled. |
| `community_status` | "advanced by the community" | #3582 is a full answer, not an advance. |
| `best_known`, second paragraph | "We found no resolution of the stated comparison through 18 December 2026." | A resolution was accepted one day later. The record line does not name it. |
| `best_known`, first formula | $B\le\inf C_{\rm global}<2.935875225844105$ | The lower end is out of date. The proof in #3582 includes the case $u_1=u_2$, so $2.931542\le\inf C_{\rm global}$. |
| `best_known`, last paragraph | "Beating $B$ requires more than 47.44% of the **exposure** to occur with both fields on" | This tells solvers how to look for a pulse that cannot exist. |

A solver who reads the status and the record line will repeat finished work, or search for a pulse that does not exist.

**Suggested fix**

1. Set the status to solved. Say that the answer is no, that the proof is computer-assisted and AI-checked, and that it awaits expert confirmation.
2. Put #3582 in the record line, with both ranges:

```math
2.931542\le\inf C_{\rm site}\le\inf C_{\rm global}<2.935875225844105 .
```

3. Remove "We found no resolution". Mark the conditions for beating $B$ as history.
4. State what is left. For example: "The question as posed is answered: no allowed pulse has $C<B$. Not settled here: is $\inf C_{\rm site}$ strictly smaller than $\inf C_{\rm global}$, and what are the two exact values?" The current statement excludes this comparison. It says that it "does not ask whether addressing improves on [...] the unknown global optimum".

There are two precedents. PC-9504 had one yes/no question and an accepted negative answer. After the upheld challenge [#13089](https://github.com/OpenRSI-Foundation/physics-commons/issues/13089) it is marked solved, and its `still_open` text begins "The question as posed is answered". The same type of report for PC-90539 was upheld in [#13493](https://github.com/OpenRSI-Foundation/physics-commons/issues/13493).

**Disclosure.** I am a contributor to #3582. For this reason I did not rely on its verifier or on its acceptance. I checked the proof again with new code, as described below.

### Evidence and references

**Sources opened**

1. The PC-90370 record in the site's [`data/commons_founding.json`](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), read on 29 December 2026 (HTTP Last-Modified: 29 December 2026, 10:05:11 GMT). The record has `status: open` and `checked: 2026-12-19`. It lists #3582 with grade A.
2. Y. Zhao et al., "Certifying the Rydberg-exposure limit of a globally driven controlled-Z gate", [arXiv:2611.07388v2](https://arxiv.org/abs/2611.07388v2), 12 November 2026.
   - Theorem 2, Eq. (30), gives $C^*\ge B:=2.931287735220$ for one global field.
   - Eq. (31) gives $C^*<2.935875225844105$.
   - Page 11 is the source of the question: "whether continuous pulse shaping with site-resolved fields can undercut the certified bound remains an open question".
3. Accepted result [#3582](https://github.com/OpenRSI-Foundation/physics-commons/issues/3582), its maintainer comments, and its [proof at the pinned commit](https://github.com/hmyuuu/OP/blob/6e4b2c769a37f316632465ef65d370e60023d576/problems/PC-090370-rydberg-cz-exposure-floor/proof.md).
4. Proposal [#3314](https://github.com/OpenRSI-Foundation/physics-commons/issues/3314). It says what a negative answer needs: "prove $C\ge B$ for all allowed pulses", with both site controls, the nonsymmetric excited direction, free phases at closure and all finite durations. The proof covers each item.
5. Accepted result [#3581](https://github.com/OpenRSI-Foundation/physics-commons/issues/3581), a weaker bound $C>2.52512$. It does not settle the question.
6. The PC-9504 record with #13089, and #13493, as precedents.

I found no challenge to PC-90370 among the open and closed issues on 29 December 2026.

**Why the bound holds**

Write $z=(g_1,r_1,g_2,r_2,G,b_1,b_2)$ and $h=1.465771$, so $2h=2.931542$. Let $J$ change the sign of $(G,b_1,b_2)$. The witness is a function $V(x,z)$ on $0\le x\le h$. It is a piecewise polynomial in $x$ and a polynomial in $z,\bar z$. The code checks three facts:

- **Start.** $V(0,z)=I>0$ at the initial state, and also after any local phase rotation of it.
- **End.** $V(h,Jz)=-V(h,z)$.
- **Drift.** For all normalized $z$ and all $|u_1|,|u_2|\le1$, $D_zV[\dot z]+c\,\partial_xV\ge-c\,E(x)$, with $\int_0^hE\,dx<I$.

*Step 1.* Suppose that an exact pulse has $C\le2h$. $C=0$ is impossible, because then nothing is excited and no gate occurs. Put $\lambda=2h/C\ge1$ and use the clock $x(t)=\lambda\int_0^tc\,dt'$. It reaches $h$ at the time $t_*$ when half of the exposure is spent.

*Step 2.* The equations are linear in the fields, and $u/\lambda$ is still allowed. So the drift fact gives $\frac{d}{dt}V\ge-\dot x\,E(x)$. Integrate it. The result is $V(h,z(t_*))\ge I-\int_0^hE\,dx>0$.

*Step 3.* Run the pulse backwards from its end and apply $J$. This path obeys the same equations with fields $-u_j(T-t)$. The closure rule $G=-g_1g_2$ makes its first state a phase rotation of the initial state. It also spends $C/2$ up to $t_*$. So Step 2 gives $V(h,Jz(t_*))>0$.

*Step 4.* This contradicts the end fact. Therefore $C>2h=2.931542>B$. ∎

*One field value is enough for the drift check.* $V$ and $c$ do not change under phase rotations of $u_1$ and $u_2$. This moves the check from $u_1=u_2=i$ to all $|u_1|=|u_2|=1$. The inequality is affine in the fields, so it then holds for all $|u_j|\le1$.

**Independent check**

`verify_challenge.py` uses only the Python 3 standard library. Each accept or reject decision uses integers or exact fractions. The witness coefficients are those of #3582 and are embedded as data with a pinned hash. The code that checks them is new. It derives the time derivative from the equations printed on the card.

| Check | Result |
| --- | --- |
| Start value $I$ | $374999/10^{12}$ |
| $\int_0^hE\,dx$ | about $7.663\times10^{-9}$ |
| Exact margin $I-\int_0^hE\,dx$ | $\frac{91833926061274321177557}{250000000000000000000000000000}\approx3.673\times10^{-7}$, the same fraction as in #3582 |
| Drift inequality at 1000 random rational states with random allowed fields | 0 violations |
| Pulse $\pi$ on atom 1, $2\pi$ on atom 2, $\pi$ on atom 1 | exact CZ closure, $C=7\pi/4$, so the pulse class is not empty |

The negative controls fail as they must:

- One changed square factor is rejected.
- The wrong closure sign $G=+g_1g_2$ is rejected.
- The same witness stretched to claim $2.935876$ is rejected. That claim would contradict Eq. (31) of arXiv:2611.07388v2.
- With separate fields for each input sector, the paper proves that the infimum is zero (Theorem 4). There the drift inequality is violated at 9 of 1000 random points.

Run `python3 -I -B verify_challenge.py`. It needs no network and takes about 20 seconds. The option `--live` also reads the current public card. The expected output is in `verification_output.txt`.

### Exploit submission

_No response_

### Affected submission

None. Accepted results #3582 and #3581 are used as evidence and are not disputed.

### AI trajectory

_To be added by the submitter: link to the redacted session trace of this run (Claude Code, `claude-opus-5-6`)._

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
