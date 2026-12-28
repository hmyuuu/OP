# PC-1552: settled[1] credits its source with a no-go proof it does not contain

**Recommendation: challenge the second "Already settled" item.** The card says that Wiersig and Rotter (2026) prove that exceptional points (EPs) "give no fundamental SNR divergence over optimal regular resonances", Sec. 1. The paper has no such theorem. The card also omits the main comparison. The paper shows that the quantum Fisher information (QFI) is larger at an EP than at a regular mode with the same decay rate, when internal loss is small.

| Check, exact arithmetic | EP | Regular mode, equal decay rate | Ratio |
|---|---:|---:|---:|
| Two rings, no internal loss | 1024/γ² | 256/γ² | 4 |
| Three rings, no internal loss | 4096/γ² | 576/γ² | 64/9 |
| Two rings, internal loss κ | 1024γ⁶/(γ+2κ)⁸ | 16γ²/(γ/2+κ)⁴ | 4/(1+2κ/γ)⁴ |

The last ratio falls below 1 at κ = (√2−1)γ/2. The correct entry is therefore conditional. The sibling card PC-377 already describes the same paper that way.

## Files

| File | Content |
|---|---|
| [challenge.md](challenge.md) | Draft in the `[Challenge]` form layout, with replacement text |
| [sources.md](sources.md) | Primary sources, page and equation map, exact quotes, card versions |
| [log.md](log.md) | Redacted activity log and duplicate search |
| [verify_challenge.py](verify_challenge.py) | Exact check, standard library only |
| [verification_output.txt](verification_output.txt) | Saved output of that script |

## Reproduce offline

Run from this directory with Python 3.9 or later. It takes under one second.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -S -B verify_challenge.py
python3 -I -S -B verify_challenge.py | diff -u verification_output.txt -
```

The first command exits with 0 and its last line starts with `PASS`. The comparison prints nothing. The script also feeds itself seven wrong inputs and exits with an error if any of them is accepted.

## Scope and limits

- This challenges one literature entry. The problem statement and its open status are not disputed.
- Part of the entry is defensible. An EP is not generally the best operating point, and the draft says so.
- The peak value (729/256)/κ² for the EP at fixed κ is computed here from Eq. (77). The paper only plots it, in Fig. 5(b).
- Nothing was posted. The contributor must decide the licence box and both credit boxes before any submission.

STATUS: READY_TO_CHALLENGE
