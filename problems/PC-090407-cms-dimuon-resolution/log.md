# Research and Verification Log — PC-90407

- **Date:** 2026-12-19
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Retrieved required NanoAOD branches from CERN Open Data (`doi:10.7483/OPENDATA.CMS.ZQS3.LGLP`) via HTTP byte ranges, ran the reference serial selection, and matched the pinned 1,492,071-row skim SHA-256 (`591913983a1ed383ff539d5635bd6dbdba77d4c7fda327d6d304fa3b9e77f8e3`) exactly.
2. Trained and tuned strictly on the 35 training and 11 validation runs (no test runs touched during development), freezing three 11,024-bin tables: main (`gain3`, $S = 1.17559\ \mathrm{GeV}$ validation), intermediate (`gain1`), and tracking-only control (`gain0`, no momentum-spectrum prior).
3. Evaluated frozen tables with unmodified v1.1 `check.py` on the 13 held-out test runs: main table accepted at $S = 1.1817365 \pm 0.0097541\ \mathrm{GeV}$ ($2.458\%$ improvement over pilot $1.2115156\ \mathrm{GeV}$, $9.51$ paired SE); tracking-only `gain0` accepted at $S = 1.2036934 \pm 0.0098813\ \mathrm{GeV}$ ($0.646\%$ improvement, $3.34$ paired SE; $3.60$ SE on 500 resamples). Byte-for-byte reproducible on retraining.
4. Independently replayed `python3 -B -IS -W error verify_all.py` in an isolated temporary directory: exit code `0`, byte-for-byte match against `verification_output.txt`, and confirmed `python3 -O verify_all.py` exits with code `1`.
