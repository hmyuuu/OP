# Redacted work log · 28 December 2026 (Asia/Taipei)

This record summarizes the session’s tool requests, results and checks. It omits local paths, private identifiers, unrelated results and the downloaded catalogue. It is a reconstruction from the session, without a raw transcript export.

## Scope and selection

1. Read `BRIEF.md` before inspecting the work area. Set `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` and `RAYON_NUM_THREADS=1` for local commands, with the same single-thread setting for other common numeric runtimes. No process pool was used.
2. Used GitHub read operations for the Physics Commons challenge template, catalogue index and public instructions. Retrieved the public statement data by HTTPS GET after the web reader could not open the large JSON. The local copy had 11,261 entries. Applied the ten exclusions before selecting statements for inspection. Kept the work on sensing, estimation and quantum control. No gated checker packages or private tests were accessed.
3. Compared selected entries against the public literature, proposal text, implementation or prior issue discussions as appropriate. An apparent coupling normalization issue in PC-3840 was covered by an earlier challenge. The phase convention of the pinned PC-90121 Hamiltonian agreed with the statement. Earlier work on timed state transfer was acknowledged in the existing review for PC-90519. None of these leads was carried forward.
4. Selected PC-90930 after comparing the unrestricted Lindblad matrices with the asserted finite sum of exponentials. The official data carry both that sentence and the clarification on static energy shifts. The former is the subject of this report.

## Evidence and duplicate checks

5. Opened the Müller–Strunz v1 PDF directly. Read the definitions and construction in Eqs. (2)–(8). Opened the Alford–Bettmann–Landi PDF and the publisher’s date record. Matched its Eq. (32) to the drift in the first paper and checked the polynomial factor in Eq. (33). Links, version dates and conventions are in [sources.md](sources.md).
6. Queried GitHub issues in `OpenRSI-Foundation/physics-commons` across all states. The query `is:issue "PC-90930"` returned #7911, #8854, #9027 and #9659. The title query `is:issue in:title "[Challenge]" "PC-90930"` returned #9659 only. Explicit searches for the number returned one open and three closed issues, and the challenge query returned one open and zero closed. Reviewed the bodies, comments, linked solution arguments and the maintainer response. The existing challenge addresses a static shift. The two accepted arguments already allow general matrix drifts.
7. Chose $S=Z/2$ and strictly positive damping on both modes. Checked the square-zero matrix and the positive spectrum, then evaluated the undriven coherence at integer times from zero through six. A preliminary floating-point calculation gave a determinant near $-6.35\times10^{-5}$. The final script makes no decision from those rounded samples.
8. Integrated the degree-96 exponential series using rational arithmetic and bounded the Taylor remainder. The resulting determinant interval excludes zero after allowing the stated diamond error. The minimum count is two for this instance. That establishes a physically admissible optimizer outside the claimed exact form. It leaves the general asymptotic comparison unresolved.

## Local delivery

9. Prepared a draft with the ten template headings and the specified contributor. Left personal permissions unchecked. Ran `python3 -I -B -S verify_challenge.py` and captured its output in `verification_output.txt`. The calculation uses the standard library, no network and no hidden input.
10. Checked the draft against the template labels, contributor line, title and notation. Compared a fresh verification run with the saved output. No issue, message, repository update or other material was posted online.
