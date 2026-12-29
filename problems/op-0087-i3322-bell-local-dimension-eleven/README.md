# OP-0087: I3322 in local dimension eleven

**Status: Partial Result.** The question "is β₁₁ > 1/4?" is **not** settled here.

## What is proved

A state is *aligned* if its Schmidt vectors are vectors of the canonical (Jordan) bases of (A₁,A₂) and (B₁,B₂).
All known finite-dimensional strategies above 1/4 cited in the problem are of this kind.

**Theorem.** For projective A₁, A₂, B₁, B₂ and arbitrary A₃, B₃:

* Every aligned state with Schmidt rank at most 11 has I3322 ≤ 1/4. The bound is attained.
* An aligned state above 1/4 needs an open chain with at least 12 vertices or a closed chain with at least 14.
  So its Schmidt rank is at least 12, and 12 is attained.

The proposal says that the known chain argument leaves out two cases: cycles, and states without alignment.
This result closes the first case at dimension 11. The new part is the bound for closed chains with up to 12 vertices.
The open-chain bound and the 12-dimensional example are due to Falconi (arXiv:2612.40716v2).
They are checked again here with independent code.

## What is not proved

* States that are not aligned are not covered. No reduction to aligned states is claimed.
* The bracket 1/4 ≤ β₁₁ ≤ 0.250876 is unchanged.
* The first crossing dimension is still only known to lie in {7,…,12}.
* The proof and the code have had no independent review.

## Files

| File | Content |
|---|---|
| `proof.md` | Full proof, scope and references |
| `verify_all.py` | Verifier: exact integers, rationals and Q(√3), standard library only |
| `verification_output.txt` | Saved output of the verifier |

No companion certificate file is needed. The verifier builds the weights and then checks them exactly.
The folders `work/` (floating-point exploration) and `lit/` (downloaded papers) are not part of the proof.

## Reproduce

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B -I verify_all.py > out.txt && diff out.txt verification_output.txt
```

Python 3.8 or newer. About 10 seconds on one core. The exit code is 0 only if all checks pass and all seven
negative controls are refused.

## Contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
