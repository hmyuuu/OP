# OP-0019 local review package

This directory contains a local proposal package for the optics and photonics problem in `proposal.md`. It is a question about whether the logarithmic loss in the coded-diffraction lower-isometry theorem of Cai, Jin, Wu and Xia can be removed. No issue, comment, pull request or other public material was created.

## Files

- `proposal.md` is the Physics Commons `[New problem]` draft with the twelve required sections.
- `sources.md` records the primary paper, the adjacent literature, direct PDF checks and the uniqueness audit.
- `verify_all.py` is a Python 3 standard-library verifier. It uses exact integer and rational arithmetic for the finite checks and has deliberate failing controls for the mask law, Fourier normalization, numerical witness, erased-pixel witness, form headings, baseline and citation.
- `verification_output.txt` is the exact stdout produced by the verifier from this directory.
- `log.md` is the chronological audit record and lists the remaining limitations.

The source PDF and Commons JSON snapshots were kept in the prior review package because the requested filesystem boundary permits them to be read but asks that this workspace contain the six deliverables only.

## Reproduce the checks

Run from this directory with one thread per numerical backend.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 verify_all.py > /tmp/op0019-verification.txt
cmp verification_output.txt /tmp/op0019-verification.txt
python3 -m py_compile verify_all.py
```

`cmp` must produce no output. The verifier prints the expected `REJECT (expected)` lines because the negative controls are required to fail. A successful last line is:

```
PASS all requested checks. Finite checks do not settle the open probability bound.
```

## What is checked

The exact checks validate the eight-atom bounded-erasure mask law, direct Fourier intensities versus the lifted operator, the full 256-entry expected Gram identity, a deterministic 16-mask design and its PSD equality witness, an invisible erased-pixel witness, and exact union probabilities for one through three masks. The form checks validate all twelve headings, display-math fences, the source identifier and canonical page links, the proposed coefficient, the published `log^4(2n)` squared baseline, the noise conversion, and unchanged review checkboxes.

The finite design and erased-pixel calculations are sanity checks. They do not prove or disprove the all-dimensional, high-probability assertion. Expert review is still required for the probability and dimension quantifiers before any submission.

## Current disposition

The package is internally consistent and ready for a human to review. The only external-audit limitation is that a fresh GitHub API refresh during this retry could not resolve `api.github.com`; the prior live search and its HTTP-200 Commons snapshots are documented in `sources.md` and `log.md`. This package remains local.
