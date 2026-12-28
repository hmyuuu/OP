# PC-90121 challenge package

**Finding.** The card's success test is met by its own listed schedule after `dt -> max(0.02, 0.9999*dt)`.
The total drops from 67.463150572 to 67.456412257 and every constraint still holds.
The listed record is also 22.97% longer than accepted result #2081.

| File | Content |
|---|---|
| `challenge.md` | Text for the GitHub challenge form |
| `verify_challenge.py` | Self-contained certified check with negative controls |
| `verification_output.txt` | Output of the check: 21/21, exit 0 |
| `sources.md` | What was opened and what each source supports |
| `log.md` | Work log, including rejected candidates |

## Run

Needs Python 3 and numpy. It is single-threaded, offline, and takes about 17 s.

    python3 verify_challenge.py            # 19 checks

To also compare the embedded arrays with the pinned files (21 checks):

    curl -sSfLo challenger.json https://raw.githubusercontent.com/radiatus-generis/rydberg-ghz-transfer/f4895731b565c6f23c56ad9e67653943107b577e/challenger_submission.json
    curl -sSfLo accepted.json https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/3ab8ce81e50c53e2e18ee5fba97cddaecf5f2c45/problems/PC-090121-rydberg-ghz/static-radius/submission/submission.json
    python3 verify_challenge.py --compare challenger.json accepted.json

Exit status is 0 only if every claim holds and every negative control is rejected.

## Before posting

- Nothing has been posted.
- The license and credit boxes in `challenge.md` are unticked. They are the contributor's to accept.
- The benchmark's own checker was not run. See `log.md`.

The embedded pulse arrays come from two repositories under Apache-2.0. The script names both.
