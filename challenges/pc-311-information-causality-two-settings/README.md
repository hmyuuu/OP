# PC-311: information causality already fails at two settings

**Finding.** The first `settled` line of PC-311 says that information causality (IC) is refuted by counterexamples with *three* binary settings per party, while generalized IC recovers the two-setting boundary. The abstract it cites (arXiv:2610.06604, v2 of 16 December 2026) gives a counterexample with *two* settings per party.

**Fix.** Replace the line, and point the two sources pinned to v1 to v2. Replacement text is in `challenge.md`.

**Scope.** This is an error in a record line. It does not solve PC-311, which stays open. Issue #2141 (upheld) reported the same paper version against PC-2373. That entry was fixed and PC-311 was not.

| File | Content |
|---|---|
| `challenge.md` | Text for the GitHub challenge form |
| `verify_challenge.py` | Verifier with negative controls; standard library, single-threaded |
| `verification_output.txt` | Output of the `--live` run, with exit code |
| `sources.md` | Sources opened, versions, hashes, passages used |
| `log.md` | Work log, rejected candidates, duplicate screen, limits |

```
python3 verify_challenge.py          # offline
python3 verify_challenge.py --live   # also checks the live record (downloads about 62 MB)
```

**Exact:** validity of P\*, the non-quantum certificate (−1/8), the TLM test (8/15 < 1) and the contraction bounds (11/12 ≤ 1).
**Floating point:** the scan of 65,536 small protocols and the comparison with the paper's 0.724.
**Taken from the paper:** the theorem that turns the contraction bounds into IC for all protocols.

**Before posting:** three boxes in `challenge.md` are left unticked for the contributor (CC BY licence, authorship offer, name display). Nothing has been posted.
