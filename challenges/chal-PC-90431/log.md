# Redacted audit and verification log

27 December 2026 · CHAL-0002 · PC-90431

This is a selected technical record of an AI-assisted audit. It includes public tool inputs, observed result fields, the commands used for the certificate and the rejection messages. The supplied directories did not contain a full session export. Local account paths, private conversations and unrelated tool output are omitted. No remote issue, comment, repository or file was created or changed.

## 1. Scope and screening

Read `BRIEF.md` first. The catalogue snapshot had 11,257 rows and generation time `2026-12-24T09:56:37Z`. Screened for quantum information, POVMs, incompatibility, Bell correlations, steering, contextuality, and state, process and shadow tomography. Used both the topic metadata and title/statement searches. Excluded PC-7697 and identifiers found in the all-state challenge-title scan. Performed a separate issue and comment search for the selected card.

- The first selection had 407 identifiers. The title scan removed 76. Five key-distribution or authentication-related entries were set aside. A second pass added 28 cards.
- Retrieved the individual HTML pages and live JSON records. Checked for the correct PC number in each page title and a complete HTML response, retrying failed downloads. The final check returned 354 distinct cards, zero missing pages and zero matches with the exclusion list.
- Direct PDF requests used the URLs on the cards and arXiv PDF URLs extracted from their references, descriptions and progress notes. The main extraction pass found 975 distinct arXiv identifiers after version suffixes were collapsed. All 975 produced a PDF response in at least one version. Some required an alternate version. Publisher links and citations without arXiv URLs received separate checks, including searches by title. Some publisher and repository PDFs remained inaccessible. A successful PDF response establishes retrieval only. Detailed equation checks were concentrated on the strongest leads.
- This is a targeted screen. It does not certify the entire catalogue or every cited version. All seven linked background papers and the additional primary works named on the selected card were opened directly. The challenged estimate was checked against the exact version named on that card.

<details>
<summary>354 individual live card numbers, with the PC prefix omitted</summary>

```text
  247   270   275   281   283   296   308   311   345   393   840   852
 1189  1201  1203  1204  1409  1410  1419  1425  1426  1722  1739  1741
 1743  1822  2103  2111  2114  2182  2261  2303  2304  2313  2372  2374
 2375  2578  2579  2594  2711  2920  2924  2932  3091  3094  3101  3106
 3107  3110  3112  3114  3400  3401  3409  3993  3995  4231  4358  4369
 4370  4430  4515  4802  5093  5369  5546  5551  5552  5553  5561  5643
 5656  5960  6182  6206  6341  6343  6347  6348  6525  6845  6847  6940
 6977  7068  7069  7271  7276  7277  7278  7280  7693  7694  7717  7724
 7732  8221  8340  8343  8344  8555  8556  8560  8562  8711  8717  8718
 8720  8724  8897  8901  8903  9169  9197  9504  9505  9649  9655  9857
 9973  9978  9989 10051 10052 10054 10055 10067 10072 10073 10271 10277
10279 10280 10281 10283 10418 10420 10471 10473 10474 10477 10484 10488
10686 10969 10970 10971 10973 10978 10979 10980 10981 10982 11083 11107
11108 11110 11112 11163 11165 11171 11173 11437 11439 11440 11460 11614
11624 11625 11626 11629 11630 11709 11804 11808 11810 11814 11815 11816
11817 11818 11819 11820 11821 12180 12181 12182 12187 12418 12419 12624
12852 12860 12899 13088 13090 13367 13369 13541 13543 13545 13735 13810
13817 13823 13947 13949 14012 14016 14018 14019 14020 14151 14164 14331
14336 14337 14469 14477 14478 14479 14480 14807 14809 14812 14813 14814
14816 14969 15091 15092 15094 15096 15097 15105 15106 15130 15463 15468
15486 15745 15749 15822 15823 15824 15825 15926 16114 16115 90038 90039
90042 90045 90052 90053 90062 90066 90108 90131 90134 90138 90144 90145
90150 90154 90162 90168 90177 90179 90189 90193 90194 90222 90226 90227
90245 90253 90259 90273 90293 90294 90295 90296 90300 90301 90303 90304
90306 90307 90312 90313 90315 90320 90321 90322 90323 90324 90327 90331
90332 90334 90335 90339 90342 90344 90388 90408 90413 90421 90426 90429
90430 90431 90443 90444 90446 90448 90449 90453 90454 90460 90477 90484
90485 90486 90487 90488 90489 90492 90499 90528 90531 90536 90539 90560
90573 90574 90578 90584 90585 90586 90630 90631 90632 90633 90670 90809
90893 90900 90916 90950 90954 91135
```

</details>

Examples of the comparison scope included process fidelity from symmetric POVMs (15823), incompatibility under depolarizing noise (12419), Bell locality (8560, 9857), steering (12418), KCBS measurement order (90259), pure-state tomography (90388), classical shadows (90162) and list-dependent shadow tomography (90304). No other claim is advanced here.

## 2. Selected public tool record

| Operation | Input | Observed output |
| --- | --- | --- |
| HTTP GET, twice | `https://openrsi.foundation/openrsi-physics/commons/p/PC-090431/` | Two byte-identical HTML responses with title PC-90431. |
| HTTP GET and Python JSON decoding | `https://openrsi.foundation/openrsi-physics/data/commons/p/4521.json`, key `PC-090431` | `checked = 2026-12-19`. The complete decoded `best_known` field occurs in the entity-decoded card HTML. |
| Web PDF open and direct download | `https://arxiv.org/pdf/2411.04035v4` | PDF, 46 pages, v4 dated 2 September 2026. |
| PDF text extraction and visual inspection | `pdftotext -layout fff.pdf fff.txt`, printed pp. 17 and 23 separately rendered | Eq. (72) uses the complementary tolerance on the upper side. The block-size condition appears before (126), and the proposed size is given after (131). |
| Web open | `https://link.springer.com/content/pdf/10.1007/s00220-026-05719-w.pdf` | Redirect to publisher HTML with publication date 28 August 2026. |
| GitHub file read | `OpenRSI-Foundation/physics-commons`, `.github/ISSUE_TEMPLATE/challenge-problem.yml` | Ten field labels. Selected the statement option because the domain of the asserted estimate is wrong. |

The PDF location table, links and snapshot hashes are in [sources.md](sources.md).

## 3. Duplicate search

Searched `OpenRSI-Foundation/physics-commons` across open and closed issues on 27 December 2026. GitHub issue search used `is:issue` with no state restriction except where explicitly indicated. The REST requests also supplied `state=all`.

| Search input | Result |
| --- | --- |
| `"PC-90431"` | 2 results, #3531 and #3985. REST `incomplete_results=false`. |
| `"PC-90431" is:open` | 0 |
| `"PC-90431" is:closed` | 2 |
| `"90431" in:title,body,comments` | Same two issues |
| `"PC-090431"` | 0 |
| `"[Challenge]" "PC-90431"` | 0. REST `incomplete_results=false`. |
| `label:type:challenge "90431"` | 0 |
| `"[Challenge]" "2411.04035"` | 0 |
| `"[Challenge]" "asymptotic equipartition"` | 0 |

Reviewed #3531 and #3985, including two comments on each. The first is the accepted problem proposal. The second is an accepted solution about fixed tolerance. Its upper error term can grow proportionally to $(1-\varepsilon)^{-1/2}$ at fixed $n$. This does not give the disputed dependence on the cube root of a logarithm. No matching challenge or maintainer correction was found. The universal wording is still present on the captured live card.

## 4. Exact verification

Python 3.14.7, standard library only, single process. The verifier uses arbitrary-precision integers and rational numbers. It checks an exact test, a cube identity and a monomial identity in $t$. The printed table is illustrative. The proof of admissibility and the general calculation are in [challenge.md](challenge.md).

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_challenge.py > verification_output.txt
```

The capture exited 0. A second execution gave the same stdout. The complete capture is [verification_output.txt](verification_output.txt).

```text
$ python3 -I -B -S -O verify_challenge.py
Refusing optimized Python (-O or -OO). Run without optimization.
exit 1

$ python3 -I -B -S -OO verify_challenge.py
Refusing optimized Python (-O or -OO). Run without optimization.
exit 1

$ python3 -I -B -S verify_challenge.py --negative-control underaccept
REJECTED: test violates the acceptance constraint
exit 1

$ python3 -I -B -S verify_challenge.py --negative-control nonoptimal
REJECTED: feasible test misses the exact minimum
exit 1

$ python3 -I -B -S verify_challenge.py --negative-control equality
REJECTED: upper bound is not violated
exit 1
```

The first two failures ensure optimized execution is refused. The three remaining failures reject a test with insufficient acceptance, a feasible test falsely labeled optimal and a case of equality falsely labeled a strict violation.

| File | SHA-256 |
| --- | --- |
| `verify_challenge.py` | `f3a86ff5ea1a6acdb6f8c8009615fc2f3eccfbd71547e68ecab9a5a56c15f43d` |
| `verification_output.txt` | `cd4b5158dc1219f692979c93a2c668c89424bb75c5ac4c889ce2fdb53b66f334` |
