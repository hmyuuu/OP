# Independent Review of Physics Commons #4495 (PC-6130)

- **Reviewed submission:** https://github.com/OpenRSI-Foundation/physics-commons/issues/4495
- **Verdict:** `Found a gap or error` (headline arithmetic reproduces from the supplied scores, but the promised cross-fold separation fails: **219 distinct ComCat earthquakes** contribute to both training and test outcomes across two overlapping finite-rupture pairs — Peru `official20010623203314130_33`/`usp000aj40` sharing 59/60 events, and Sumatra `official20070912111026830_34`/`usp000fn2b` sharing 160/163 events — because epicentre distance exceeds 200 km while 100 km rupture-patch scoring volumes overlap)

## Verification

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B verify_review.py
```

## Files

- [review.md](review.md)
- [verify_review.py](verify_review.py)
- [verification_output.txt](verification_output.txt)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
