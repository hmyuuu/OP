# CHAL-0010 · PC-6178

**Finding.** [PC-6178](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6178) attributes the star-routing question to a ring-shift study. The [ring paper's outlook](https://arxiv.org/pdf/2402.07990v2#page=15) suggests applying its method more widely. [Devulapalli et al., §VI](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=14) pose the extension beyond the time restriction in their star bound. The proposed correction changes two source roles and preserves the question and its listed solution.

- [challenge.md](challenge.md) contains the local issue draft. The publication license and optional credit consents remain for the contributor to decide. Nothing was submitted.
- [sources.md](sources.md) maps the preprint and journal page numbers and checks the control model and error convention.
- [log.md](log.md) records the audit and duplicate searches. It is a redacted summary of the run.
- [verify_challenge.py](verify_challenge.py) and [verification_output.txt](verification_output.txt) provide a reproducible check and its saved live output.

## Reproduce

Run from this directory with Python 3. The first command after the export uses only the standard library. The second also requires `curl`, Poppler's `pdftotext` and network access to the public card and four PDFs.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_challenge.py
python3 -I -B -S verify_challenge.py --live | diff -u verification_output.txt -
```

The live check reads five public resources sequentially into memory. A successful comparison produces no diff. For saved inputs, `--snapshot DIR` accepts `p308.json`, `earliest.pdf` and `ring.pdf` (2402.07990 v1 and v2), `star.pdf` (2505.16948 v1) and `journal.pdf` (the NIST copy).

The program checks document identities, page locations, permutations and the arithmetic in a restricted-case example. The attribution follows from reading the cited passages. A changed document hash calls for renewed inspection. The searches in the log are a dated snapshot.

STATUS: READY_TO_CHALLENGE
