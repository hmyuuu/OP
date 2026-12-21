# Independent Review of Physics Commons #4125 (PC-1039)

- **Reviewed submission:** https://github.com/OpenRSI-Foundation/physics-commons/issues/4125
- **Verdict:** `Found a gap or error` (pinned verifier reproduces all scientific fields in 239.34 s and finite numerical certificates pass independent checks, but three substantive proof errors remain: (1) printed Mandelstam integration domain admits an unphysical branch — explicit counterexample $s=12, t=64, a=400, b=5$; (2) claimed exact even-spin asymptotic screening rate is unproved because $Q_J$ is not a finite polynomial; (3) reported normalized ratio $`\mu_8/\mu_7 \approx 2.57`$ is false — independent enclosures give $`4.875 < \mu_8^{(M_{-3})}/\mu_7^{(M_{-3})} < 4.988`$)

## Verification

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B verify_review.py
```

Independently checks both dual objective bounds, all 8 screening-kernel norm intervals, the kinematic counterexample to the printed Mandelstam domain, the $`\mu_8/\mu_7`$ ratio enclosure, and all 8 independent mutation controls (plus 1 negative-weight mutation of the submitted verifier in the disposable replay).

## Files

- [review.md](review.md)
- [verify_review.py](verify_review.py)
- [verification_output.txt](verification_output.txt)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
