# [Challenge] PC-280: "Best listed" all-POVM local model stops at 0.57519, but accepted #5117 reaches 0.631964 for the same threshold

### Problem

[PC-280](https://openrsi.foundation/openrsi-physics/#commons/p/PC-280) · Can general measurements lower the Werner-state Bell-locality threshold?

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The [current card](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/d2075b3a7ff32ed5cfded620a5fcac0de90cac11/data/commons/p/14.json) (checked 28 December 2026) ends `still_open` with this sentence:

> The best listed two-sided all-POVM local model reaches v > 0.5751923676 (#2323), conditional on the unrefereed projective input 0.6888 of Goel’s preprint.

**Both parts are out of date.** The catalogue has accepted two stronger results for the same quantity. They are filed under PC-1740, and PC-280 does not mention them.

| Result | Two-sided bound, all finite qubit POVMs | Accepted (UTC) | External projective certificate |
| --- | --- | --- | --- |
| #2323, on the card | $v>0.5751923676$ | 17 Dec 2026 | Yes, 0.6888 |
| [#4156](https://github.com/OpenRSI-Foundation/physics-commons/issues/4156), missing | $v=5/8=0.625$ | 21 Dec 2026 | Yes, 0.6888 |
| [#5117](https://github.com/OpenRSI-Foundation/physics-commons/issues/5117), missing | $v=157991/250000=0.631964$ | 23 Dec 2026 | **None** |

PC-280 and PC-1740 define the same threshold. Both use one copy of $v|\psi^-\rangle\langle\psi^-|+(1-v)I_4/4$, finite lists of arbitrary POVMs on both sides, and shared randomness. The catalogue's own [record for #5117](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/d2075b3a7ff32ed5cfded620a5fcac0de90cac11/data/records/r/PCR-5117.json) says that it "improves" PCR-2323, the PC-280 result.

This matters for the question asked. With the December 2026 interval for $K_G(3)$ quoted on PC-279, $v_{\rm proj}>0.69193845$. The possible room between $v_{\rm POVM}$ and $v_{\rm proj}$ is then about 0.060, not 0.117. A solver who trusts the card could submit a "new record" of 0.60 that is already beaten. PC-280 stays open, because no result reaches $v_{\rm proj}$.

**A wrong ID in the same statement.** The card says "A written two-sided all-POVM construction for PC-104 reaches v = 501/1000", and repeats "PC-104" in `settled`. [PC-104](https://openrsi.foundation/openrsi-physics/commons/p/PC-000104/) is "Abundance of faint dwarf satellites around nearby galaxies". Issue #780 answers *Problem 104*, the benchmark task `frontier-werner-povm-bell`. The two number series differ.

**Best defence.** The two results sit on another card, and they are AI-checked, not refereed. But PC-280 already lists #780 from another problem, and it already lists an unrefereed preprint with that label. The repair below keeps the labels.

**Requested repair.**

1. `statement`, last sentence. Keep it and add:
   > Two later accepted results, filed under PC-1740, go further. #4156 (AI-checked) gives v = 5/8 and uses external certificates. #5117 (AI-checked; preprint hexagon:2612.05955v1, unrefereed) gives v = 157991/250000 = 0.631964 and uses no external projective certificate.
2. `still_open`, last sentence. Replace it with:
   > The best listed two-sided all-POVM local model reaches v = 157991/250000 = 0.631964 (#5117, AI-checked, unrefereed). It does not use the projective input of Goel’s preprint.
3. `settled` and `sources`: add #4156, #5117 and [hexagon:2612.05955v1](https://hexagonmath.org/2612.05955v1).
4. `statement` and `settled`: replace "PC-104" with "Problem 104 (task frontier-werner-povm-bell, #780)".
5. Cross-link PC-280 and PC-1740, so that the next record updates both. The PC-1740 statement still gives only $1/2\le v_{\rm POVM}$. That is true, but its own accepted results are stronger.

### Evidence and references

- S. Petkov, *Bell Locality of Two-Qubit Werner States under Arbitrary General Measurements*, [hexagon:2612.05955v1](https://hexagonmath.org/pdf/2612.05955v1), 22 December 2026. Theorem 1 (p. 2) states the bound for all pairs of finite-outcome qubit POVMs. Table 1 (p. 3) lists 0.57519236, 0.625 and 0.631964 in one column. Accepted as #5117 on [23 December](https://github.com/OpenRSI-Foundation/physics-commons/issues/5117#issuecomment-7975577585).
- X. Huang, #4156, accepted on [21 December](https://github.com/OpenRSI-Foundation/physics-commons/issues/4156#issuecomment-7920131731). It also claims 0.627 if one adds a cited bound on $K_G(3)$.
- D. Goel, [hexagon:2612.01720v1](https://hexagonmath.org/pdf/2612.01720v1), 13 December 2026, Theorem 1.4. This is the source of the 0.6888 input.
- S. Pokutta, [Lemmata entry, 14 December 2026](https://github.com/ZIB-IOL/lemmata/blob/b44b8f3a5aba458a114655fc99d8528e7c15720c/docs/grothendieck-lower-bounds/index.md): $1.44434386422<K_G(3)<1.445215237167$. Unrefereed; used only for the size of the remaining gap.

**Not a repeat of earlier reports.** [#2253](https://github.com/OpenRSI-Foundation/physics-commons/issues/2253) added #780 and Goel's 0.56095. [#6062](https://github.com/OpenRSI-Foundation/physics-commons/issues/6062) added #2323 and supplied the sentence quoted above. That repair was announced as live on 24 December, after both missing results had been accepted. Neither report mentions #4156 or #5117.

**What I checked.** I did not rely on the "accepted" label alone. I read the proof of Theorem 1 and wrote a separate checker for its finite certificate. It uses the author's data files, but none of the author's code.

- The symmetry group, the 122-vertex polytope and the inscribed ball of radius 31251/31250 pass in exact $\mathbb Q(\sqrt5)$ arithmetic.
- My own enumeration finds 922,571 extreme measurements in 7,971 orbits, as stated.
- All 7,971 orbits pass the response conditions in double precision. Alice's largest residual is $1.208624\times10^{-6}$, against an allowed $1.209\times10^{-6}$. The only orbit within $10^{-7}$ of that limit also passes exactly. Bob's smallest normalized response is $1.36\times10^{-5}$.
- The last step gives $v_{\rm cert}=7182277825536/11365009196875=0.6319641014\ldots$ in exact arithmetic.
- Five corrupted or overstated inputs to the proof are rejected.

**Limits.** I did not run the author's verifier or compile the Lean files. I did not replay the certificates of #4156. The repair does not depend on #4156, because 0.631964 is larger.

**Quick reproduction of the ordering.**

~~~python
from fractions import Fraction as F
e = F(1209, 10**9)
S = e*(1 + 2*4*F(16,10) + 3*2*F(27,10) + 61 + 3*F(7,4)*F(17,10))   # eq. (21)
v = F(79,125)*F(31251,31250)**2/(1 + S)                             # eq. (22)
print(v, float(v), F("0.5751923676") < F(5,8) < F(157991,250000) < v)
~~~
~~~text
7182277825536/11365009196875 0.6319641014906426 True
~~~

### Exploit submission

_No response_

### Affected submission

None. No solution is challenged. #4156 and #5117 are the omitted results.

### AI trajectory

`log.md` contains a summary of the AI-assisted research and checks. A full session export is not attached.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
