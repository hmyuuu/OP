# CHAL-0033 audit log

28 December 2026. Condensed and redacted record. Nothing was posted online. All GitHub and web access was read-only.

## Scope

1. Read the brief first. Worked only in the chat workspace. Every calculation ran in one process with one thread. No large-memory job was needed.
2. The first turn ended in a network error and left the workspace empty. All work below was done after that.
3. Cloned the public repository at commit `05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc`. Read the challenge form and the 11,272-row problem index.
4. Filtered titles and summaries for estimation, metrology, tomography, measurement, control and related terms. Dropped every target on the brief's exclusion list.
5. Listed the issues labelled `type:challenge` in all states and used the PC numbers in their titles to skip targets already challenged.
6. Downloaded about 940 cards and read roughly 150 statements.

## Candidates checked and dropped

| Card | Check | Outcome |
|---|---|---|
| PC-90528, Pauli settings for overlapping tomography | Compared the listed bounds 85 and 604 with Colbourn's table, the `ca-tools` table and the QArena board | The listed bounds beat both tables. The board now shows 603 for 100 qubits. One setting on a live board is a weak finding |
| PC-15823 and PC-15825, process-fidelity certification | Re-derived the gap formula, the mixture parameter and the leading coefficient by hand | Correct |
| PC-90240 and PC-90441, displacement lattices | Checked cell areas and the vacuum threshold by hand | Correct |
| PC-90544, GKP infidelity exponent | Checked the net noise variance and the inradius bound by hand | Correct |
| PC-90974, PC-91027 | Checked the quoted constants by hand | Correct |
| PC-852 | Checked that the two lower endpoints are consistent with each other | Consistent |
| PC-13543 | The page's own review note says an earlier public proof settles it | Already known to the maintainers |

## PC-1822

1. The card defines a baseline $I_0$ and then prints an autocorrelation with no $I_0$ term. Expanding the product gives the extra terms $`I_0^2+I_0\Delta I\langle Q\rangle`$.
2. Opened the review that poses the problem. Eq. (52) subtracts $I_0$. Opened the published PRL that introduced the inequality. Eq. (3) subtracts $I_0$. Rendered both pages and read the equations as images.
3. Opened the preprint of the 2010 experiment. It subtracts $\bar X$ from the measured signal.
4. Considered the reading in which "autocorrelation" means subtraction of the measured mean. It gives $G-\langle Q\rangle^2$. That keeps the inequality valid but does not give the card's formula unless $\langle Q\rangle=0$. This is stated in the draft.
5. Found that the card's averages also lack the source's time-average subscript. Kept this as a secondary point.
6. Looked for the same current model in related cards. PC-344, PC-1821, PC-1823, PC-1824, PC-8629, PC-10801 and PC-11376 do not use it.
7. Read issues #3055, #3338 and #8083 with comments, and the proof behind #3055. No one reports the missing baseline. The proof uses a baseline-subtracted record, so the accepted result stands.
8. Repeated the duplicate searches listed in `sources.md`. No challenge on PC-1822 was found.

## Verification

- `verify_challenge.py` uses exact fractions and the standard library. It exits 0 in about two seconds.
- It enumerates all white-noise records on a five-site ring for a noninvasive and an invasive detector, and checks each term of the expansion.
- It checks 8,176 combinations of periodic history and lags. The source inequality always holds and its maximum is 1.
- Four mutated claims each exit 1: `omit-baseline`, `subtract-baseline`, `threshold`, `discriminates`. The default run also requires all four to be rejected.
- `python3 -OO` gives the same output, because the checks do not use `assert`.
- With `--card`, the verifier confirmed the quoted passages in the live JSON.

## Limits

- The bound on $`|I_0/\Delta I|`$ is sufficient. It was not shown to be sharp.
- $I_0=10\Delta I$ is an illustration. No device value is claimed.
- The quantum value uses the source's formula in its weak-coupling limit. It was not re-derived from a stochastic master equation.
- The final journal PDFs of the review and of the 2010 experiment were not opened. Their arXiv versions were used.
- The challenge concerns the statement only. It does not answer the open question.
