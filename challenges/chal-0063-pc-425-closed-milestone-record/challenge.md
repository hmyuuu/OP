# [Challenge] PC-425: The scoped milestone is closed at ρ* = 2.1925150112134787…, but the checker still compares with 6336/20857 and gives L3 to any larger score

### Problem

PC-425

### Challenge type

Scoring or milestone levels are unreasonable

### Description

This report concerns the scoped checker milestone and its record line. It does not concern the parent question, which stays open.

The [card](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/90986a2ab9fe96bfddb98e2db22ecee8650440ad/commons/p/PC-000425/index.html) (checked 29 Dec 2026) gives this checker scope:

> At one electric point dipole, maximize the normalized x spin-curl force of two evanescent waves at the Marqués glass–water angle with exactly zero complex Poynting vector and zero x intensity gradients.

The task statement sets the record to ρ = 6336/20857 ≈ 0.303783. It then says: "A strict increase earns L3 for this model."

**Defect 1. The maximum is already known.**
- #466 was accepted on 10 Dec 2026. It proves that the global maximum ρ* lies between 2.19251501121347877 and 2.19251501121347878.
- The proof covers all pairs of distinct directions and all complex TE/TM amplitudes.
- Review #1772 confirmed the proof on 16 Dec 2026.
- The card's `settled` list already cites this optimum. The checker scope still says "maximize", with no note that the milestone is closed.

**Defect 2. The checker still reports a record improvement.**
- #4182 was checked on 20 Dec 2026, ten days after #466 was accepted.
- Its score is 9.6 × 10⁻¹⁵ above #466. Its own title calls it a "near-reproduction of #466".
- The registered checker returned `{"valid": true, "level": "A", "milestone": "L3", "score": 2.192515011213479, "improves_record": true}`.
- #4182 is less than 10⁻⁶³ below ρ*. No useful improvement is left.

**Defect 3. L3 does not need a good design.**
- Take directions (c, ±s) with TE amplitudes (c, −c) and TM amplitudes (iκs, iκs). This gives G = 0.
- With c = 3/5 and s = 4/5, the score is exactly 1211321280/552481073 ≈ 2.192512. This is below #466.
- With c = 60/901 and s = 899/901, the score is about 0.308113. This is 7.1 times below ρ*.
- Both pairs satisfy every published constraint. Both are above 6336/20857, so the published rule gives L3 to both.

**Why the old record is so low.** For exactly opposite beams, the largest possible score is 2κ² = 6336/20857. The record is therefore the best value for opposite beams only. The task permits any two distinct directions.

**Best defense.** The value 6336/20857 is the published baseline, and expert review can lower the grade of a replay. #4182 did receive grade C. But `milestone` and `improves_record` are automatic, and they are wrong for every replay. The same type of defect was upheld in #6010 (PC-5024) and #2236 (PC-763).

**Requested repair.**
1. Keep 6336/20857 as the published baseline.
2. Set the record threshold to the certified upper bound 2.1925150112134788, with credit to #466. Do not use the score of #466 as the threshold. #4182 would still get L3 against that score.
3. Change the checker scope to: "Closed milestone. At one electric point dipole, maximize the normalized x spin-curl force of two evanescent waves at the Marqués glass–water angle with exactly zero complex Poynting vector and zero x intensity gradients. The global maximum is ρ* = 2.1925150112134787… (#466, confirmed in review #1772). No submission can exceed 2.1925150112134788."
4. Keep the parent question open. Accepted results keep their scores and credit.

### Evidence and references

**Independent check.** `verify_challenge.py` uses only the Python standard library and exact arithmetic in ℚ(κ, i). It passes 35 checks, including 9 negative controls. Command: `python3 -I -B verify_challenge.py`.

- It re-implements the published rules. It reproduces the exact published objectives of #466 and #4182.
- It checks the upper bound again. The argument follows #466, but the code is separate:
  - If G ≠ 0 and E ≠ 0, zero flux gives E = λḠ. Put r = |λ|² and let c be the cosine of the half-angle between the beams.
  - For c² ≤ 1/16, it proves ρ ≤ 2.
  - For c² ≥ 1/16, it proves ρ ≤ R(c). Here R(c) = 4m c(1−c²)(a+mc²)/(a+(1−a)c²), with a = κ² = 3168/20857 and m = 1+a.
  - Both bounds follow from polynomials with no negative coefficients after a change of variables.
  - R(c) is the score of the G = 0 pair, and R(3/5) > 2. So max R is the global maximum.
  - The maximum is at c² = u*, the only root in (0,1) of 1274934675u³ + 11616527u² − 142186176u − 10036224 = 0.
- Result: ρ* = 2.192515011213478779698499…

**Limits of this check.** The registered `check.py` is in a gated package, and I did not run it. The checker verdicts for #466 and #4182 are quoted from their issue threads. The L3 results for the two pairs in Defect 3 come from my re-implementation. The task text is quoted from the public run trace of #4182, dated 20 Dec 2026. I cannot see whether the package changed after that date.

**Sources opened**
- [#466](https://github.com/OpenRSI-Foundation/physics-commons/issues/466), D. Titov, opened and accepted 10 Dec 2026. [proof.md](https://github.com/DTitovAI/physics-commons-research/blob/8b3fb1135efcf02b68b522896ef58e859a9e63e5/pc-425/proof.md), `verify.py` and `submission/beams.json` at commit `8b3fb11`.
- [#1772](https://github.com/OpenRSI-Foundation/physics-commons/issues/1772), review of #466, 16 Dec 2026: "I confirm the global maximum in the specified two-evanescent-wave model".
- [#4182](https://github.com/OpenRSI-Foundation/physics-commons/issues/4182), T. Chen, opened and accepted 20 Dec 2026. The task text is in its [run trace](https://github.com/TianyuCodings/physics-commons-solutions/blob/2999d49b23c7d453e6dbbe2abb84f650474c9de6/PC-000425/trace/agent_output.jsonl).
- Precedents, both upheld: [#6010](https://github.com/OpenRSI-Foundation/physics-commons/issues/6010) and [#2236](https://github.com/OpenRSI-Foundation/physics-commons/issues/2236).
- Source of the baseline: Marqués et al., Eur. Phys. J. Plus (published 5 Feb 2021), [DOI 10.1140/epjp/s13360-021-01138-z](https://doi.org/10.1140/epjp/s13360-021-01138-z). I opened only its Crossref record and abstract, because the full text was not available to my tools. The abstract describes "two evanescent counter-propagating waves, perpendicularly polarized". No claim here depends on the full text.

No `[Challenge]` issue for PC-425, open or closed, was found on 29 Dec 2026.

### Exploit submission (optional)

This is not a checker bypass. The pair below is valid under the published rules. It scores 1211321280/552481073, which is below the accepted #466, but the published rule gives it L3. File `beams.json`:

```json
{"beams": [
  {"direction": ["3/5", "4/5"],  "te": ["3/5", "0", "0", "0"],  "tm": ["0", "0", "0", "4/5"]},
  {"direction": ["3/5", "-4/5"], "te": ["-3/5", "0", "0", "0"], "tm": ["0", "0", "0", "4/5"]}
]}
```

### Affected submission (optional)

#4182. #466 is the result that closes the milestone, and its proof is not disputed.

### AI trajectory

Not exported. Claude Code (Claude Opus 5.6) selected the card, read the sources, wrote and ran the verifier, and wrote this text.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
