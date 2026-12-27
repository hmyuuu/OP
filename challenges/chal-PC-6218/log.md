# PC-6218 audit log

28 December 2026, Asia/Taipei. This is a condensed record of the checks and outputs. All shell runs set `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` and `RAYON_NUM_THREADS=1`. Public source downloads and temporary renderings stayed in the chat workspace.

## Screening

1. Read `BRIEF.md` first. Fetched the issue form and public problem index through GitHub. Applied the exclusions before reviewing individual records. Filtered by quantum control, estimation, metrology, thermometry, phase sensitivity, speed limits and related terms. Inspected selected Founding and Community statements in the public JSON. No gated datasets or private tests were used.
2. Compared feedback-control normalizations with the primary PDFs. A closed challenge already addressed PC-3840. PC-3842 had a recorded counterexample, and PC-3403 already had details of sampling constraints in solution threads. Set these aside. The discussion of losses and emitter inhomogeneity in the conclusion of [arXiv:2504.05111](https://arxiv.org/pdf/2504.05111) made an apparent source discrepancy for PC-5965 insufficient. Checked the star-routing model and thermometer statements without identifying a fatal contradiction.
3. Selected PC-6218 because its first `settled` item makes a testable numerical attribution. The public JSON had 11,261 entries. Checked the standalone HTML separately. It shows the experiment and the last-check date but omits this record line. The challenge names the JSON field precisely.

## Primary evidence

- Downloaded the catalogue, the two preprints and journal article, and retrieved the journal metadata. The first network attempt failed to resolve the catalogue host. The authorized public fetch succeeded. A publisher PDF request returned HTTP 503. The Purdue-hosted journal PDF opened through the web reader and downloaded successfully on an HTTP/1.1 retry. Links and filenames are in [sources.md](sources.md).
- Used `pdftotext -layout` on the preprints and `pdftotext -raw` on the journal PDF. Read the preprint's p. 2 to p. 3 continuation, which gives $6\times10^{-28}$ N m for 100 s and $6\times10^{-27}$ N m per square root hertz. The journal version reports different values.
- Poppler emitted font-weight warnings and replaced the minus sign in one equation. Rendered the page with `pdftoppm -singlefile -f 3 -l 3 -scale-to 1550 -png ahn-published.pdf fig3`. Visually checked the exponent, both columns below Fig. 3, the nanosphere identification, the formula following Eq. (3) and the spectral axis of panel e. The authors' 100 s normalization multiplies both central value and uncertainty by ten. The journal spectral value divided by the catalogue's rounded value is 10.5. The preprint gives a factor of 15.
- Read Fig. 3 of the revival proposal and checked that the independent variable is an applied torque. A spectral amplitude divided by that torque retains a square-root time unit. This defeats the catalogue's comparison even if its numerical exponent alone is changed.

## Prior reports

Used GitHub search scoped to `OpenRSI-Foundation/physics-commons` with the state filter omitted for all states. Repeated the first two queries separately for open and closed issues.

| Issue search | Results |
| --- | --- |
| `is:issue "PC-6218"` | 0 open, 0 closed |
| `is:issue "PC-6218" "[Challenge]"` | 0 open, 0 closed |
| `is:issue "PC-006218" in:title,body,comments` | 0 |
| `is:issue "1908.03453" in:title,body,comments` | 0 |
| `is:issue "nanorotor" "Challenge"` | One unrelated cooling report, #2225 |
| `is:issue "torque" in:title "[Challenge]"` | Two unrelated reports, PC-8228 and PC-5426 |

Read the maintainer outcome on #2225. It concerns different data on PC-1208. The literal PC-6218 search across titles, bodies and comments also returned zero. No matching pull request across all states or commit was found. The downloaded record still contained the disputed value.

## Reproduction

Ran these commands with the public input files in the working directory.

```sh
python3 -I -B verify_challenge.py --sources .
python3 -I -B verify_challenge.py --catalog founding.json
python3 -I -B verify_challenge.py > verification_output.txt
```

The full run produced the following source checks before the arithmetic in [verification_output.txt](verification_output.txt).

```text
PASS  PC-6218 settled[0] text and source match the audited entry
PASS  Ahn et al. DOI and online date 2020-01-13
PASS  Ahn preprint pp. 2-3, torque, duration and sensitivity
PASS  Journal PDF p. 3, duration, sensitivity, Fig. 3e and nanosphere
PASS  Revival preprint p. 9 gives a torque in N m
```

The public evidence supports a record correction only. No submission was sent.
