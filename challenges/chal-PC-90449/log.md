# Redacted AI work log · PC-90449

The audit ran on 28 December 2026 in Asia/Taipei. This record gives selected tool calls and results in execution order. Local paths and account data are omitted. The times below are UTC checkpoints on 27 December.

## Screening

1. Read `BRIEF.md` first. Retrieved the public repository README, form and catalog instructions with GitHub file reads. Read the Physics Commons field listings and fetched `commons_founding.json`. The first network attempts failed. A retry returned the 60,999,640-byte catalog. Local calculations ran with `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` and `RAYON_NUM_THREADS=1`.
2. Filtered the catalog by number and topic, then compared the full statements and background results. Examples include the jointly measurable noise model on PC-13543, the two biased trine families on PC-11819 and the endpoint and adaptive bounds on PC-90299. Direct PDF checks on [measurement incompatibility](https://arxiv.org/pdf/1906.00448), [biased trines](https://arxiv.org/pdf/2008.10100v2) and [Pauli tomography](https://arxiv.org/pdf/2601.04444) did not support a fatal discrepancy there.
3. GitHub issue search for `"PC-90196"` returned a closed challenge covering the older output-dimension record. Dropped that lead.
4. Read the `best_known` field of PC-90449. The attributed rank-five construction starts from a matrix described as having ordinary rank eight. Subtracting a rank-one matrix can reduce rank by at most one. This prompted a direct source comparison.

## Source and duplicate checks

- Opened the full public card with a read-only HTTP request and compared its entity-decoded HTML with the catalog. The check `line.strip() in decoded_html` on the line containing `birank` returned `True`. The page lists 19 December 2026 as its last check.
- Opened the Chen–Đoković PDF on arXiv and checked the pinned v1 separately. Page 3 gives ranks eight for the partial transpose and five for the original. Page 4 subtracts the product projector from the latter. Corollary 6 provides an independent obstruction because a one-copy-undistillable two-qutrit NPT state needs partial-transpose rank nine. The literal construction allows at most six.
- Checked the authors' earlier definition in the 2012 PDF and both publication dates on the APS journal pages. Used the arXiv equation numbering throughout. The publisher's 2016 PDF did not load through the browser tool.
- By 16:35 UTC, GitHub issue searches across both states had returned three hits for the problem number and zero combined with `"[Challenge]"`. Read the issue bodies and comments and checked pull requests and commit messages. [sources.md](sources.md) gives the queries and dispositions.

## Exact check

Used the paper's parameter $b=1$ and chose $t=(12+5i)/13$ to keep all complex entries rational. Then $`\cos\theta=119/169>1/2`$, $`\sin\theta=120/169>0`$ and $`0<\theta<\pi/3`$. Multiplying Eq. (1) by 1728 clears denominators. For the ordered pairs $(01,10),(12,21),(20,02)$ the blocks are

```math
\begin{pmatrix}169&-119+120i\\-119-120i&169\end{pmatrix}.
```

On $(00,11,22)$ the diagonal entries are 238 and the off-diagonal entries are $-119$. The verifier computes Eq. (2) from Eq. (1) by partial transposition on Alice.

The first run gave the expected ranks but stopped at `w outside PT kernel`. The witness used the phase for transposing Alice twice. The card tests Bob's partial transpose, so starting with $\sigma^{T_A}$ gives $\sigma^T$ before subtraction. Conjugating the phase in the witness corrected this convention. No matrix, tolerance or requested property changed.

For the source lower bound, the script verifies that $3(1728)\sigma^{T_B}-50(3I-|\omega\rangle\langle\omega|)$ is positive semidefinite for the unnormalized $\omega=\sum_{i=0}^2|ii\rangle$. The squared overlap with $\omega/\sqrt3$ is at most $2/3$ on unit Schmidt-rank-two vectors. The resulting bound after subtraction and normalization is $(50/(3\cdot1728)-1/144)/(1-1/144)=7/2574$.

By 16:38 UTC, `python3 -I -B verify_challenge.py` returned the following results.

| Check | Source matrix | Matrix matching the card's birank |
|---|---:|---:|
| Output rank | 5 | 8 |
| Partial-transpose inertia (positive, negative, zero) | (8, 1, 0) | (5, 1, 3) |
| One-copy test | Lower bound $7/2574$ | Witness $-25/48334$ |

The source output also has expectation $-25/72501$ on the normalized maximally entangled vector of Schmidt rank three. This verifies NPT without contradicting its one-copy bound. The full standard output is in [verification_output.txt](verification_output.txt). Repeating with Python's `-O` flag gave an empty diff.

The proof concerns a public construction and uses no hidden tests. The minimum possible rank remains open. All work stayed local apart from reading public sources. No issue was filed.
