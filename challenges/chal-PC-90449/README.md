# PC-90449 · Rank-five NPT candidate

**Ready for a local review.** The [public card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090449/) reverses the two ranks of the starting matrix in the Chen–Đoković construction. The starting state must have rank five and partial-transpose rank eight. The reversed choice makes the claimed rank unreachable and makes every valid NPT output distillable on one copy. The challenge leaves the overall minimum-rank problem open.

The general proof uses two rank inequalities and Corollary 6 of [Chen and Đoković](https://arxiv.org/pdf/1602.04416v1). The example holds the product vector and subtraction size fixed while exchanging the two source matrices. Exact arithmetic gives a positive lower bound of $7/2574$ for the intended one-copy test and an explicit negative expectation of $-25/48334$ for the reversed choice.

## Reproduce offline

Run these commands from this directory with Python 3.9 or newer. Only the standard library is needed. An empty comparison means the output matches.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B verify_challenge.py | diff -u verification_output.txt -
```

The program uses integer complex entries and exact rational elimination on real symmetric matrices of size at most 18. It checks positivity, trace, ranks, partial-transpose spectra by sign, the source lower bound and the rank-two witness. It does not test all copy counts.

## Materials

- [challenge.md](challenge.md) is the proposed issue with all ten form sections.
- [sources.md](sources.md) records the card, primary publications, version dates and duplicate searches.
- [log.md](log.md) is a redacted record of the audit, including selected tool inputs, outputs and a corrected witness convention.
- [verify_challenge.py](verify_challenge.py) and [verification_output.txt](verification_output.txt) are the reproducible check and its captured output.

No issue or material was posted. The draft leaves the contributor's publishing license, authorship and public-display choices unchecked. The license checkbox is mandatory on the submission form. The work log includes selected actions and results. No full session export is attached.
