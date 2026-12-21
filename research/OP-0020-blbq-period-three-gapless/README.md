# OP-0020 · Period-three excitations in a spin-one chain

**Recommendation — READY_TO_PROPOSE for human review.** No issue was posted. The [draft](proposal.md) asks whether the strictly positive excitation energy at momenta $\pm2\pi/3$ vanishes as the ring grows, for every fixed biquadratic-to-bilinear coupling ratio $`\gamma>1`$.

[Ferydouni and Nachtergaele, §6.2, p. 30](https://arxiv.org/pdf/2609.38074) explicitly state the underlying conjecture. The draft selects its spectral part. It fixes periodic lengths $3n$ so that both momenta occur exactly, and excludes every state at the ground energy. These choices make the claim testable without assuming a unique ground state. The literature and duplicate searches on 21 December 2026 found no resolution or matching Physics Commons proposal. Their coverage is recorded in the log.

## Package

| File | Purpose |
|---|---|
| [proposal.md](proposal.md) | One issue draft in the current Physics Commons form |
| [sources.md](sources.md) | Direct PDF and publication links, page references and normalization checks |
| [log.md](log.md) | Redacted search history, catalogue hashes, issue results and near matches |
| [verify_all.py](verify_all.py) | Offline Python 3 checker for exact finite benchmarks and draft conventions |
| [verification_output.txt](verification_output.txt) | Verbatim standard output from the document check |
| [README.md](README.md) | Reproduction instructions and limits |

Only these six files belong to the handoff. The local `catalogue-cache/` directory holds the downloaded public search inputs. The checker does not need them.

## Replay

From the workspace root, run this command with Python 3 and no external packages. The recorded run used Python 3.14.7.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py --proposal proposal.md
```

For byte comparison in a shell with `cmp`, pipe that command's output to `cmp - verification_output.txt`. With no arguments, the script checks its embedded cases and seven negative controls in isolation. With the draft supplied, it additionally checks the title, heading order, selected mathematical conventions, PDF identifiers, unconfirmed checkboxes and printed table. All twelve negative controls must be rejected for the full run to succeed. An unexpected result raises an exception and exits unsuccessfully.

## What the numerical checks establish

1. The script constructs the two-site interaction from spin-one ladder matrices and compares it entry by entry with the swap and singlet formula in the source notes. It then includes each periodic bond once and checks translation invariance.
2. Both energy and translation commute with total spin rotations. Every joint eigenspace decomposes into integer-spin multiplets, each containing a state with total magnetic number $M=0$. Restricting to $M=0$ therefore preserves every joint energy and momentum. Its dimensions for $L=3,6$ are 7 and 141.
3. The real subspace $\ker(I+T+T^2)$ combines the two conjugate momentum sectors. Each translation orbit of length divisible by three contributes two independent differences between its three residue-class sums. Other orbits contribute zero. This gives dimensions 4 and 48. The two complex sectors have equal minima by conjugation.
4. For a basis matrix $B$ and rational test energy $p/q$ with $`q>0`$, the checker determines the sign of the least eigenvalue relative to the test energy by symmetric fraction-free elimination on $q B^\mathsf{T}H B-p B^\mathsf{T} B$. Positive definiteness certifies a lower endpoint. A negative direction certifies an upper endpoint. Singular positive semidefiniteness certifies equality. All pivots and divisions are checked with integers.
5. The target sector lies strictly above the global minimum for every printed example. Thus no projection away from a degenerate ground level is needed in these cases. The script subtracts opposite interval endpoints to bound the gap and rejects incorrect data, including a missing bond and a ground energy substituted for the sector energy.

These checks calibrate signs, units and boundary conditions. The open problem requires a proof for arbitrarily long rings. The program cannot certify such a proof or establish literature completeness.

## Publication boundary

The form retains a contributor placeholder and four unchecked confirmations. No identity, affiliation, licensing agreement, authorship or display consent was supplied. The research log is a local summary. No public materials or trajectory link was created. The draft is ready for review before any decision to publish.
