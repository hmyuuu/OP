# PC-90407: A narrower $Z \to \mu\mu$ peak from per-muon momentum corrections in CMS 2016 open data

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-90407
- **Proposal issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/3276
- **Status:** Improvement of the published record (pinned v1.1 checker accepts the 11,024-bin per-muon correction table at $S = 1.1817 \pm 0.0098\ \mathrm{GeV}$, a $2.458\%$ improvement over the pilot $1.2115\ \mathrm{GeV}$ at $9.51$ paired standard errors; tracking-only control `gain0` also improves by $0.646\%$ at $3.34$ paired SE; level-0 self-check pending official level-2 audit)
- **Verification:** `python3 -B -IS -W error verify_all.py` reproduces `verification_output.txt` byte-for-byte; `python3 -O verify_all.py` exits non-zero as designed.

## Summary of Results

1. **Main 11,024-bin per-muon table (`submission/corrections.json`):** Combines Rochester UL2016 postVFP scale (224 bins), a jointly fitted regularized beam-spot + primary-vertex transverse impact-parameter correction (1,296 bins), and a slope-limited single-muon momentum-spectrum prior (9,504 bins), trained strictly on the 35 chronological training runs (906,116 pairs) and tuned on the 11 validation runs (228,939 pairs). On the 13 held-out test runs (296,534 fixed $Z$ pairs), the unmodified v1.1 checker accepts the table at **$S = 1.1817365 \pm 0.0097541\ \mathrm{GeV}$**, improving on the pilot ($1.2115156\ \mathrm{GeV}$) by **$0.0297791 \pm 0.0031304\ \mathrm{GeV}$** ($2.458\%$, $9.51$ paired SE over 100 resamples; $9.81$ SE over 500 resamples).
2. **Tracking-only control without momentum-spectrum prior (`submission/control0/corrections.json`):** Using only the joint impact-parameter geometry fit plus constant scale ($R = 1.0002$, unit logarithmic slope) gives **$S = 1.2036934 \pm 0.0098813\ \mathrm{GeV}$**, improving on the pilot by $0.0078222 \pm 0.0023453\ \mathrm{GeV}$ ($0.646\%$, $3.34$ paired SE over 100 resamples; $3.60$ SE over 500 resamples), separating genuine tracking gain from spectrum-prior shrinkage.
3. **Full reproducibility and guards:** All three tables reproduce byte-for-byte on retraining, pass every v1.1 scale/retention/quantile guard, and are audited by `verify_all.py` (126 independent Poisson deviance checks within $10^{-5}$ plus 4 negative controls).

*Independent results using CMS open data (`doi:10.7483/OPENDATA.CMS.ZQS3.LGLP`); not CMS results or CMS calibrations.*

## Files

- `proof.md` — Full derivation, training/validation/test protocol, spectrum-shrinkage caveats, and held-out audit.
- `submission/` and `submission.zip` — Complete v1.1 submission package (`corrections.json`, `training_manifest.json`, `train.py`, `serial_skim.py`, `requirements.lock`, `control0/`, `control1/`, `official*.txt`, `evidence.json`, `peaks.svg`).
- `peaks.svg` — Held-out $Z$ peak comparison plot.
- `verify_all.py` — Standalone Python 3 standard-library offline verifier (including 4 expected-rejection negative controls).
- `verification_output.txt` — Verbatim stdout from `python3 -B -IS -W error verify_all.py`.
- `sources.md` — Primary literature and dataset links.
- `log.md` — Research and verification log.
- `trace/` — Sanitized run trace.
- `SHA256SUMS` — File integrity checksums.
