# [PC-141] Work log for the SU(2) transfer gap bound (Yang–Mills Track E, Block YM-E1)

**Contributor** · Huai-Ming Yu

### Problem

PC-141 · Yang–Mills Track E · Block YM-E1

## 2026-12-21 15:55:49 UTC

Selected the open [YM-E1 block](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E1/) from the [19 December roadmap](https://openrsi.foundation/openrsi-physics/data/yangmills.json). Open and closed "YM-E1" issue searches in OpenRSI-Foundation/physics-commons returned [4208](https://github.com/OpenRSI-Foundation/physics-commons/issues/4208) and [4220](https://github.com/OpenRSI-Foundation/physics-commons/issues/4220), both roadmap challenges, and no closed hits. Two broad open searches hit transport errors. Retried "PC-141" in titles and reviewed 27 open and 3 closed matches, including an incidental hit. "YM-B18" still has competing solution 4338. The prior accepted PC-141 index entries 693 and 1760 deal with other hypotheses. No competing E1 solution identified. Working on a discrete inequality, separate from the other agent's reserved continuum RG route.

Read the [pinned proof in #4310](https://github.com/DTitovAI/physics-commons-research/blob/9b6833b6157cc574dbaa336f55b83e4fbd0a0000/pc-141-ym-r11/proof.md) and [rStation paper 4](https://rstation.ai/problems/yang_mills/papers/4). The former uses increments among many intermediate rectangular tori to propagate a 0.97 two-cube test. Numerical exploration of simply refining their path gave a marginal improvement on that test. Switched to a single spatial torus and two time lengths. The large-side transfer permits using the last direction alone as an upper bound on pressure for every future transverse box. The [Fedotkin abstract](https://doi.org/10.5281/zenodo.25166286) also considers single-torus pressure. Aim for a quantitative finite-regulator comparison for the whole vacuum complement.

## 2026-12-21 16:00:39 UTC

Direct iteration of an excited trace R_h on transverse rectangles avoids the cost of reassembling a total purity. First considered exact doubling. The worst volume factor of eight forced a loss near 9/L. Tried dilation factors between 1.15 and 2.5 in scalar majorants. Selected s' = ceil(3s/2), h' = s, initially h = floor(2s/3). The first transverse extension cancels a trace term exactly. With v the transverse volume ratio, the next cost bounds grow by at most 151/100. Found linear excited-weight bounds 5/3, 14/5, 5 times the old R_h when R_h ≤ 1/125. Thus R_s ≤ (5 R_h)^(s/h). The summable exponent loss is log(125)/floor(2L/3). A single purity P gives R_n ≤ (1−sqrt(2P−1))/(1+sqrt(2P−1)) for P>1/2. For L=2n this suggests P=0.95 works at large n. I will verify the rounding loss by rational bounds.

The [Grover preprint](https://arxiv.org/abs/2611.07400), [Lu preprint](https://arxiv.org/abs/2611.11049v1), [Borgs–Seiler record](https://doi.org/10.1007/BF01208780) and [Mihajlovic preprint](https://arxiv.org/abs/2611.11534v1) provide context. The metadata at the roadmap's Ursachi DOI displayed unrelated abstract material, so I make no inference from it. The paper will derive all propagation steps without using a claimed continuum construction.

## 2026-12-21 16:05:54 UTC

Drafted the proof with a separate initialization for targets with sides in [n,2n] under the total-ratio hypothesis. The observation is that transverse directions still at s have identical spectra up to permutation even after several other axes freeze. The changed subset can therefore be arbitrary. The one-torus test does not require the total ratio. A two-level example separates them. Added a many-level model with one extra sector, finite-box simple top, gap tending to zero and a purity approaching 1/2 for growing aspect ratio. It tests a proposed extension below 1/2. Added a shifted polynomial sufficient test referencing #4310, keeping the coupling of the actual selected torus.

## 2026-12-21 16:13:48 UTC

Checker results. The three rational margins are 1/60, 6263/450000 and 26533/360000. The lower certificates for the three main rows exceed 0.00961198, 0.01565745 and 0.47386853. The large-aspect certificate exceeds 0.25616656. Checked 6,561 target triples, 836 spectral comparisons and 48 exact binomial trace identities. The truncation example has M = 777,600,000,000. Degree 101 gives an upper error allowance above 0.00014443 and degree 102 gives one below 0.00005576. The integral ratio itself remains unevaluated.

Follow-up on the source comparison. The [Zenodo listing](https://doi.org/10.5281/zenodo.25410008) does contain the cited December 19 cube note despite the general record description. After the PDF viewer failed, a read-only in-memory extraction of its text showed that Ursachi already uses two time lengths at a single spatial side, a two-state bound and unit-step growth to larger cubes. Recovered the prose and section structure, not all formula glyphs. Added the credit and narrowed the comparison in both files. No claim of numerical dominance over that note. Rechecked "YM-E1" with both states and found the same two open challenges and no closed hits. "purity" with "Wilson" found 4310, 4684 and 4207 open and no closed hits. No competing E1 issue identified.

Final commands in block7 used OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1.

```sh
python3 -I -B -S verify_all.py > verification_output.txt
python3 -I -B -S verify_all.py | cmp - verification_output.txt
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

The first two commands exited 0 with identical output. Both optimized modes exited 1 as intended. All 17 negative controls failed at their assigned checks. Verified five regular deliverables, matching headers, criterion and source wording with table-safe math symbols, local links and consecutive proof tags 1–20. No earlier deliverables were changed. The native session was retained and nothing was posted. The block inequality is for expert review. Proving the positive physical input remains open.

STATUS: PARTIAL

