# OP-0027 · Periodic colored Fredkin chains

**Which configurations can reach each other, and how many connected classes support zero-energy ground states?** [Srinivasan, Kundu and Balram, Sec. IV, p. 13](https://arxiv.org/pdf/2612.18751v1#page=13) explicitly pose the classification question. The proposal specifies the matched-peak moves of [Movassagh, p. 16](https://arxiv.org/pdf/1609.09160v2#page=16) on a ring and asks for an exact count from the classification.

No duplicate was located in either live Physics Commons export or the 4,391 public GitHub issues checked on 21 December 2026. [PC-90517](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90517) cites the same preprint for a separate Motzkin spectral-gap question.

## Package

| File | Purpose |
|---|---|
| [proposal.md](proposal.md) | Local issue draft with the 12 headings in the [official form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) |
| [sources.md](sources.md) | Primary PDFs, scope of the model, correction to the one-color baseline, search counts and closest matches |
| [log.md](log.md) | Redacted work record, including search limitations and tests |
| [verify_all.py](verify_all.py) | Standalone Python 3 verifier for finite rings and proposed labels |
| [verification_output.txt](verification_output.txt) | Verbatim standard output from a successful run |
| [README.md](README.md) | Reproduction and review instructions |

The separate local audit directory holds research downloads and scratch checks. The six files above are sufficient to review the draft and reproduce the finite tests offline. Exclude the audit directory from any distribution.

## Reproduce

Run in the package directory with Python 3.8 or newer. No dependencies or network access are required.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -ISB verify_all.py
python3 -ISB verify_all.py | cmp - verification_output.txt
```

The verifier constructs connected components by inserting local projectors into an integer basis and joining endpoints. A separate depth-first traversal works with signed letters and cyclic cuts. The comparison checks each word's component and survival flag. The script also checks the one-color theorem, ten colored benchmarks, the proposal table, the headings, key move text and unmarked consent. Each `REJECT as expected` line records a deliberately incorrect input caught for the intended reason. Unexpected acceptance causes failure.

The packaged run covers 145,344 words on 18 rings. The two-color eight-site ring has 19,088 components, of which 590 support zero modes. The finite checks cannot prove an all-length formula or establish literature priority. The script also runs by itself without the draft and then skips Markdown checks.

## Optional check of a proposed labeling

Run `python3 -ISB verify_all.py --check candidate.json`. The UTF-8 JSON object must have exactly three keys.

- `s` and `N` are integers. The supported pairs are one color at lengths 3–10, two colors at 3–8 and three colors at 3–6.
- `rows` contains one two-element array per word, in lexicographic order with alphabet $`u_1,\ldots,u_s,d_1,\ldots,d_s`$ and the rightmost site changing fastest.
- Each array has the form `[17, true]`. The first item is any nonnegative integer class label. The second is a JSON Boolean saying whether the entire class is free of marks. Labels may be renamed bijectively.

The checker rejects malformed files, files over 4,000,000 bytes, split or merged classes, and incorrect flags. It never executes candidate code. A full solution still needs a proof of invariance, completeness, survival and the count for unbounded lengths and color numbers.

## Review status

The mathematical draft is ready for review. The author line remains a placeholder. An actual proposer must supply their own details and decide the license and credit checkboxes. The materials and trajectory are local. Nothing was posted.

STATUS: READY_TO_PROPOSE
