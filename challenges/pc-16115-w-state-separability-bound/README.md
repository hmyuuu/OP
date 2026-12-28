# CHAL-0034 · PC-16115

**Recommendation: challenge the upper bound in the statement.** The card asks how much of a pure m-qubit state can be mixed into white noise with full separability still guaranteed. It gives the bound ε\*(m) ≤ √3/(D+√3), D = 2^m. That bound is true, but a better one is known for every m ≥ 4.

| m | Card | Better bound | Where it comes from |
|---:|---:|---:|---|
| 3 | 0.17797 | 0.17797 | Same value, no change |
| 4 | 0.09768 | 0.09261 | Published as 0.0926 in one of the card's own sources |
| 5 | 0.05135 | 0.04708 | Proof in `challenge.md` |
| any m ≥ 4 | √3/(D+√3) | κ/(D+κ), κ = √(2m/(m−1)) | Proof in `challenge.md` |

**Strongest evidence.** Table 1 of arXiv:2210.10054 lists 0.0926 for the four-qubit W state and marks it as tight. The card cites that paper, but only its three-qubit section.

**Size of the defect.** The bound drops by 5 percent at m = 4 and by up to 18 percent at large m. The exponential rate does not change.

**Limits**

- This does not show that W states are the worst case. Four-qubit Dicke states may do better: a numerical search gave about 0.0857. That number is not certified, so the challenge does not use it.
- Two papers behind the published values are paywalled or were unavailable. I read the abstract of one (PRA 101, 012308) and could not open the other (QIP 21, 76). The values come from two open papers that cite them.
- I did not find the formula for all m in the papers I could open. The draft does not call it published.
- The accepted solution #8137 has a better rate at large m. Its explicit bound is weaker than the W bound for 4 ≤ m ≤ 41.

## Files

- [challenge.md](challenge.md): draft in the GitHub form layout
- [sources.md](sources.md): card text, paper passages, duplicate searches
- [log.md](log.md): redacted record of the work
- [verify_challenge.py](verify_challenge.py) and [verification_output.txt](verification_output.txt)

## Reproduce

Python 3.9 or later, standard library only, one thread, under one second.

```sh
python3 -IBS verify_challenge.py | diff -u verification_output.txt -
```

The command prints nothing when the output matches. Signs are decided with exact fractions. Seven false claims must be rejected.

## Before posting

Nothing has been posted. The contributor must decide on the license box and the two credit boxes, which are left unchecked.

STATUS: READY_TO_CHALLENGE
