# PC-90194 · Multimode minimum output entropy

The [Physics Commons record](https://openrsi.foundation/openrsi-physics/commons/p/PC-090194/) still describes the pure-loss problem as open for entangled inputs. [Corollary 1.2](https://raw.githubusercontent.com/openai/math/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/The-entropy-photon-number-inequality-September-24-2026/paper.pdf#page=2) of a preprint public on 6 October 2026 reports the exact minimum under the card’s hypotheses, 72 days before its literature check. At the card’s example the reported minimum exceeds the old lower bound by **0.05298250 bits per mode**.

The draft asks for a dated correction and independent review of the preprint. It preserves [submission #2788](https://github.com/OpenRSI-Foundation/physics-commons/issues/2788), which addressed the classification of minimizers. The audit checked the match of hypotheses, units, dates and values. It did not independently verify the entire proof.

## Files and reproduction

- [challenge.md](challenge.md) contains the issue draft with the ten form headings.
- [sources.md](sources.md) gives the primary sources, formula comparison and duplicate searches.
- [log.md](log.md) records the public audit steps and results.
- [verify_challenge.py](verify_challenge.py) reproduces the benchmark offline with Python 3 and the standard library. [verification_output.txt](verification_output.txt) is its expected output.

Run in this directory with one thread.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B verify_challenge.py | diff -u verification_output.txt -
```

The verifier uses integer arithmetic for the strict inequalities and high-precision decimals for the displayed values. An empty diff indicates agreement. Optional `--paper PATH` and `--snapshot PATH` arguments check the pinned PDF and the audited JSON fields against their recorded fingerprints. Source downloads are unnecessary for the default run. A changed catalogue may fail the optional snapshot check after a correction.

No issue was posted. The publication and credit boxes are blank pending the contributor’s consent. The supplied audit log summarizes the run and contains no private session export.
