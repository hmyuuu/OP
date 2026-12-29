# [Challenge] PC-10371: 500 kcounts/s at 80 MHz is 0.6% per pulse, not 4%, so the stated 13% luminescence efficiency and R/PL ≈ 3 are off by a factor 6.4

### Problem

PC-10371

### Challenge type

Other

### Description

The card gives one quantitative estimate of the unknown branching. It is the only number that a solver can compare with:

> It measured about 500 kcounts/s from the single molecule when a pulse inverts it (which the authors equate to about 4% efficiency relative to one photon per pulse) and, after correcting for a 30% detection efficiency, a luminescence efficiency of about 13%; comparing this with a simulated 45% radiative efficiency for a dipole in the cavity, it inferred only indirectly R/PL ≈ 45%/13% ≈ 3

The card also states the repetition rate: "~120 fs pulses at 80 MHz".

**These numbers contradict each other.** One photon per pulse at 80 MHz is 80,000 kcounts/s. So

```math
\frac{500\times10^{3}\ \mathrm{s^{-1}}}{80\times10^{6}\ \mathrm{s^{-1}}}=\frac1{160}=0.625\% ,
```

not 4%. The error is a factor 6.4. It is in the source paper, and the card repeats it. All later numbers inherit it.

| Step (method of the source) | Card | Correct arithmetic |
| --- | --- | --- |
| Detected counts per pulse | 4% | **0.625%** |
| Luminescence efficiency, after the 30% detection efficiency | 13% | **2.1%** |
| R/PL = 45% / PL | ≈ 3 | **≈ 22** |
| Remainder ratio (45% − PL) / PL, which the card adds | ≈ 2.5 | **≈ 21** |
| Luminescence share of the 45% dipole emission | 29% | **4.6%** |

**Why it matters.** The card asks for the fraction of excitations that ends in each channel. With the printed numbers, luminescence is a main channel, near 30% of the emitted light. With the measured count rate, the same method makes it a minor channel, near 5%. A solver who tests a rate model against "13%" or "R/PL ≈ 3" would reject a model that agrees with the measured count rate.

The card already corrects the last step of this estimate (45% includes luminescence). That correction moves the ratio only from 3 to 2.5. It misses the larger error in the first step.

**Suggested fix.** Replace the parenthesis and the numbers that follow by:

> It measured about 500 kcounts/s from the single molecule when a pulse inverts it. At 80 MHz this is about 0.6% of one photon per pulse, or about 2% after the 30% detection efficiency. (The source prints 4% and 13%, which do not follow from its count rate and repetition rate.) With the simulated 45% radiative efficiency, the source's method then gives R/PL ≈ 22, not the printed ≈ 3.

The open question stays valid. We do not claim that 22 is the true branching ratio. The method is indirect, as the card says. We claim only that the stated inputs do not give the stated outputs.

### Evidence and references

**Sources opened**

- Card PC-10371, statement in the site's `data/commons_founding.json`, generated 2026-12-24, read on 29 December 2026.
- O. S. Ojambati et al., "Quantum electrodynamics at room temperature coupling a single vibrating molecule with a plasmonic nanocavity", Nature Communications 10, 1049, published 5 March 2019, [doi:10.1038/s41467-019-08611-5](https://doi.org/10.1038/s41467-019-08611-5). We read the full text, Fig. 2, the Supplementary Information and the Peer Review File from the open-access copy [PMC6400948](https://pmc.ncbi.nlm.nih.gov/articles/PMC6400948/). The publisher's page returned HTTP 503.

**What the source says**

- *Count rate and efficiency:* "Subtracting the background contribution shows that 500 kcounts/s emerge from the single molecule when its two electronic levels are precisely inverted by an incident pulse, which is 4% efficiency compared to one photon per pulse."
- *Next step:* "From our detection efficiency of 30% the real PL efficiency is 13%".
- *Repetition rate:* "120 fs, 80 MHz repetition rate pulses tuned to 590 nm" in the results, and "a repetition rate of 80 MHz" in the Methods. We found no pulse picker or duty cycle in the text or the supplement.

**Which number is wrong?** The count rate is supported by the data, and the 4% is not. A yield of 4% at 80 MHz needs 3200 kcounts/s. Fig. 2d plots the count rate against optical field for the single molecule. Its first peak is near 1000 kcounts/s, and its highest point is near 1300 kcounts/s, with background included. So no point in the figure reaches even 2% per pulse.

**The strongest defences of the card**

- *The card only reports the source.* Yes, it says "the authors equate". But it gives the numbers without a warning, next to the 80 MHz that contradicts them. It also comments on another flaw of the same estimate, so a reader will assume that the rest was checked.
- *"About" covers it.* No. With ±10% on the count rate and ±2% on the repetition rate, the yield is 0.55% to 0.70%. A printed 4% means at least 3.5%.
- *The 4% may already include a correction.* One correction, by 30% or by 45%, gives 2.1% or 1.4%. Both together give 4.6%, but the source then applies the same 30% and 45% again. The authors' reply in the Peer Review File also excludes this: "We observe a raw PL efficiency of 0.04, which with detection efficiency of 0.3 gives actual PL efficiency of 0.13."

**Computation.** `verify_challenge.py` uses only the Python standard library and exact fractions. It reads the numbers from verbatim excerpts of the card. Run `python3 -I -B verify_challenge.py`; it takes less than one second. The output is in `verification_output.txt` and ends with `RESULT: CHALLENGE CONFIRMED`. The range of Fig. 2d was read by eye. The script uses a generous cap of 1600 kcounts/s for it.

**Negative controls.** The script rejects eight false claims. Three are altered cards that are consistent (3200 kcounts/s, or 12.5 MHz, or 0.6%); the test does not flag them. The others are: 0.625% rounds to 4%; one correction by 30% gives 4%; one correction by 45% gives 4%; both corrections together leave 13% valid; the corrected R/PL still rounds to 3.

**Prior reports.** We searched open and closed issues in this repository on 29 December 2026 for the card number, the DOI, the PMC number, the first author and the dye. We found no report on this card. Issue #12340 uses the same paper, but it concerns PC-3751 and the background correction of g²(0), not this estimate. Crossref lists no correction to the paper.

### Exploit submission

_No response_

### Affected submission

None. The card lists no submission.

### AI trajectory

The work was done in an autonomous Claude Code session (`claude-opus-5-6`). It covered the card audit, the source check, the verifier and the write-up. The redacted session trace is not linked yet; it will be added when this challenge is posted.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
