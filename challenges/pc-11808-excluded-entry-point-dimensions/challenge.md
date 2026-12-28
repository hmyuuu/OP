# [Challenge] PC-11808: entry_point sends solvers to d=6 and d=10, which the statement excludes (6+1=7 and 10+1=11 are prime)

### Problem

PC-11808

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card's `entry_point` contradicts its own `statement` and its own sources.

- `statement`: "Let d≥2 with neither d nor d+1 a prime power."
- `entry_point`: "Find improved weighted 2-design constructions with fewer bases for d=6 or d=10 by numerical optimization."

6+1=7 and 10+1=11 are primes. So both suggested dimensions are outside the problem. The first dimensions inside it are d=14, 20 and 21.

**This is not a harmless warm-up case.** The posing paper (Roy and Scott) excludes these dimensions because it already gives d+2 bases there: 8 bases for d=6 and 12 for d=10. The same paper proves m ≥ d+1, with equality only for a complete set of mutually unbiased bases (MUBs). So "fewer bases" has only one possible meaning:

- **d=6:** 7 bases, i.e. 7 MUBs. The preprint arXiv:2611.06917 gives a computer-assisted proof that no four MUBs exist in d=6. Given that result, the minimum is exactly 8, and the suggested search cannot succeed.
- **d=10:** 11 bases, i.e. 11 MUBs. That is a different listed problem, PC-11804.

**The error has already spread.** The `community_solutions` entry for #2999 on this card says that its equation "provides no value of $m_{\min}(d)$ for dimensions such as $d = 6$". The issue text and the review reply in that thread both give d=6 as an example of a dimension where neither d nor d+1 is a prime power.

**Recommended fix**

1. Replace `entry_point` with, for example: "Find exact weighted 2-designs with fewer bases than the best known in the first in-scope dimensions, d=14, d=20 or d=21." The best counts now listed on the card are 21 (#3041), 32 and 32 (#3243).
2. Add to `settled`: "If d is a prime power, the minimum is d+1. If d+1 is a prime power, d+2 bases suffice (for example d=6, 10, 12)." Source: quant-ph/0703025, Theorem 3.3 and Proposition 4.3. This explains why the statement excludes these cases.
3. In the listed result of #2999, replace the example d=6 with d=14. The rigidity theorem of #2999 is not affected.
4. Minor: the `still_open_source` locator says p. 24. The passage on weighted designs is on p. 25.

The `statement` itself is correct and needs no change.

### Evidence and references

1. **Live card**, opened 2026-12-28: https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/d9bfe8fbc7c64bd848ea46b67165c0e1773e3bd3/data/commons/p/590.json (key `PC-011808`, checked 2026-12-13). Both quotes above are from this file.

2. **Posing source.** A. Roy and A. J. Scott, J. Math. Phys. 48, 072110 (2007), doi:10.1063/1.2748617. Opened as arXiv:quant-ph/0703025v2 (17 May 2007); the numbering is that of the arXiv version.
   - Abstract: "from d + 2 orthonormal bases whenever d + 1 is a prime power, covering dimensions d = 6, 10, and 12".
   - Theorem 3.3 (p. 7): m ≥ d+1, with equality only if the bases are pairwise mutually unbiased.
   - p. 8: "M(2, 6) ≤ 8, and moreover, M(2, d) ≤ d + 2 whenever d + 1 is a prime power."
   - Proposition 4.3 (p. 11) gives the construction. Page 12 then states the remaining question: "It remains to consider upper bounds on M(2, d) when neither d nor d + 1 is a prime power." The table there lists d = 14, 20, 21, 33, … individually.

3. **Progress source.** G. McConnell and D. Gross, Quantum Inf. Comput. 8, 734 (2008), opened as arXiv:0710.1502v1 (8 Oct 2007), Sec. IV, p. 4. On dimensions that are neither an odd prime power nor p^k − 1: "The first three numbers which are not of this form are d = 14, 20 and 21."

4. **The card's `still_open_source`.** D. McNulty and S. Weigert, Quantum 10, 2051 (1 Apr 2026), doi:10.22331/q-2026-04-01-2051, Sec. 4.1, p. 25. It says that eight bases form a weighted 2-design in dimension six. It calls the minimum unknown only "In higher composite dimensions, when d ≠ p^n − 1". Both 6 = 7 − 1 and 10 = 11 − 1 have the form p^n − 1.

5. **No four MUBs in d=6.** M. Cárdenes Wuttig and J. Tindall, arXiv:2611.06917v1 (4 Nov 2026), Theorem 3, p. 6: "No set contains four or more bases." This is a computer-assisted preprint. I read the theorem but did not re-run its certificates. Only the claim "the minimum at d=6 is exactly 8" depends on it. The scope error does not.

6. **Exact computation** (Python standard library, integer and cyclotomic arithmetic, no floating point). I checked the card's equation ∑ (p_a/d) P_aj⊗P_aj = 2Π_sym/[d(d+1)] element by element.
   - d=6: the standard basis plus 7 bases from f(k) = 3^k mod 7 satisfy it, 8 in total. The vector weights are 1/42 and 1/49.
   - d=10: the standard basis plus 11 bases from f(k) = 2^k mod 11 satisfy it, 12 in total. The vector weights are 1/110 and 1/121.
   - d=14 (in scope): 21 bases from a map Z_14 → Z_20 satisfy it. This confirms the baseline in the proposed fix. I did not recompute the d=20 and d=21 counts from #3243.
   - Wrong weights, a missing basis, an altered map and a linear map are all rejected.

   The scope error alone can be reproduced with:

   ```python
   def prime_power(n):
       p = next(q for q in range(2, n + 1) if n % q == 0)
       while n % p == 0: n //= p
       return n == 1
   print([d for d in range(2, 40) if not prime_power(d) and not prime_power(d + 1)])
   # [14, 20, 21, 33, 34, 35, 38, 39]
   ```

7. **Duplicate check**, 2026-12-28: I found no open or closed challenge on PC-11808. I also searched the text and comments of #2999, #3041, #3243, #3301, #3483, #3543, #3920, #4053 and #4274. None reports the contradiction.

### Exploit submission

_No response_

### Affected submission

#2999 (only the example "d = 6"; its theorem is not affected)

### AI trajectory

The defect was found and checked with an AI agent (Claude Code). No trajectory is linked yet.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
